"""Build a zip of varlociraptor-inspect that runs fully offline.

The online version (index.html) loads stlite and Pyodide from a CDN and installs
Python packages from PyPI at startup. This script puts everything that is needed
next to index.html instead, so that the unpacked zip works without internet access:

  vendor/stlite/    the stlite runtime (the prebuilt npm package @stlite/browser)
  vendor/pyodide/   Pyodide, reduced to the packages that the app needs
  vendor/wheels/    pure Python packages that are not part of Pyodide
  licenses/         license files and a list of the bundled components

Nothing is hardcoded about versions or packages:
  * the stlite version is the one that index.html uses,
  * the Pyodide version is the one that this stlite version uses,
  * the packages are the requirements (Requires-Dist) of the Streamlit and stlite
    wheels that are part of stlite, plus the "requirements" of index.html. A
    requirement is taken from Pyodide if it has the package (and its version fits),
    otherwise the newest matching pure Python wheel is downloaded from PyPI.

Requires: python3 with the "packaging" package, pip, and internet access (only to
build, not to run).

Usage: python3 scripts/build_offline.py [output-dir]
"""

import email
import json
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
import zipfile
from pathlib import Path

from packaging.requirements import Requirement
from packaging.utils import canonicalize_name
from packaging.version import Version

ROOT = Path(__file__).resolve().parent.parent
NPM_REGISTRY = "https://registry.npmjs.org"
PYODIDE_RELEASES = "https://github.com/pyodide/pyodide/releases/download"
# stlite installs the wheels that it bundles with micropip, which is a Pyodide package
STLITE_RUNTIME_PACKAGES = ["micropip"]
TIMEOUT = 60  # seconds, for each network operation
LICENSE_FILE = re.compile(r"(licen[sc]e|copying|notice)", re.IGNORECASE)
# files of Pyodide that are not needed to run it
PYODIDE_SKIP = re.compile(
    r"(\.map|\.d\.ts|-tests\.tar|\.whl\.metadata)$|^(console\.html|fonts|python_cli_entry\.mjs)$"
)


def download(url, destination):
    """Download a file. Network operations have a timeout, so that a stalled connection fails."""
    for attempt in range(1, 4):
        try:
            with (
                urllib.request.urlopen(url, timeout=TIMEOUT) as response,
                open(destination, "wb") as out,
            ):
                shutil.copyfileobj(response, out)
            return
        except OSError as error:  # includes timeouts and connection errors
            if attempt == 3:
                sys.exit(f"could not download {url}: {error}")
            print(f"download of {url} failed, retrying: {error}")


def read_index():
    return (ROOT / "index.html").read_text()


def stlite_version(html):
    versions = set(re.findall(r"@stlite/browser@([0-9][^/\"']*)/build/", html))
    if len(versions) != 1:
        sys.exit(
            f"index.html must use exactly one stlite version, found: {sorted(versions)}"
        )
    return versions.pop()


def app_requirements(html):
    match = re.search(r"requirements:\s*(\[[^\]]*\])", html)
    return json.loads(match.group(1)) if match else []


def wheel_metadata(wheel):
    with zipfile.ZipFile(wheel) as zf:
        name = next(n for n in zf.namelist() if n.endswith(".dist-info/METADATA"))
        return email.message_from_bytes(zf.read(name))


def wheel_requirements(wheel, python):
    """The requirements of a wheel, without the ones of extras or other Python versions."""
    environment = {"extra": "", "python_version": python}
    requirements = []
    for line in wheel_metadata(wheel).get_all("Requires-Dist") or []:
        requirement = Requirement(line)
        if requirement.marker is None or requirement.marker.evaluate(environment):
            requirements.append(requirement)
    return requirements


def vendor_stlite(tmp, vendor, version):
    archive = tmp / "stlite.tgz"
    download(f"{NPM_REGISTRY}/@stlite/browser/-/browser-{version}.tgz", archive)
    with tarfile.open(archive) as tar:
        tar.extractall(tmp / "stlite", filter="data")
    package = tmp / "stlite" / "package"
    shutil.copytree(
        package / "build", vendor / "stlite", ignore=shutil.ignore_patterns("*.map")
    )
    worker = next((vendor / "stlite" / "assets").glob("worker-*.js")).read_text()
    match = re.search(r"pyodide/v([0-9.]+)/full/pyodide\.mjs", worker)
    if not match:
        sys.exit("could not find the Pyodide version used by stlite")
    return match.group(1), sorted((vendor / "stlite" / "wheels").glob("*.whl"))


def resolve_pyodide_packages(requirements, lock, python):
    """Split requirements into Pyodide packages (with their dependencies) and the others."""
    packages = lock["packages"]
    needed, others = set(), []
    todo = [Requirement(r) if isinstance(r, str) else r for r in requirements]
    todo += [Requirement(name) for name in STLITE_RUNTIME_PACKAGES]
    while todo:
        requirement = todo.pop()
        name = canonicalize_name(requirement.name)
        if name not in packages:
            others.append(requirement)
            continue
        version = Version(packages[name]["version"])
        if not requirement.specifier.contains(version, prereleases=True):
            sys.exit(f"Pyodide has {name} {version}, but {requirement} is required")
        if name not in needed:
            needed.add(name)
            todo += [Requirement(dep) for dep in packages[name]["depends"]]
    return needed, others


def vendor_pyodide(tmp, vendor, version, requirements):
    archive = tmp / "pyodide.tar.bz2"
    print("downloading Pyodide", version)
    download(f"{PYODIDE_RELEASES}/{version}/pyodide-{version}.tar.bz2", archive)
    with tarfile.open(archive) as tar:
        tar.extractall(tmp / "pyodide", filter="data")
    full = tmp / "pyodide" / "pyodide"
    lock = json.loads((full / "pyodide-lock.json").read_text())
    python = ".".join(lock["info"]["python"].split(".")[:2])

    wheels = vendor / "wheels"
    wheels.mkdir()
    downloaded = []
    requirements = list(requirements)
    while True:
        needed, others = resolve_pyodide_packages(requirements, lock, python)
        pending = [
            r
            for r in others
            if canonicalize_name(r.name) not in {w[0] for w in downloaded}
        ]
        if not pending:
            break
        for requirement in pending:
            # Pure Python wheels, in the newest version that the requirement allows
            subprocess.run(
                [
                    sys.executable,
                    "-m",
                    "pip",
                    "download",
                    "--no-deps",
                    "--only-binary",
                    ":all:",
                    "--platform",
                    "any",
                    "--python-version",
                    python,
                    "--dest",
                    str(wheels),
                    "--quiet",
                    str(requirement).split(";")[0],
                ],
                check=True,
                timeout=300,
            )
            name = canonicalize_name(requirement.name)
            wheel = next(
                w
                for w in wheels.glob("*.whl")
                if canonicalize_name(w.name.split("-")[0]) == name
            )
            downloaded.append((name, wheel))
            requirements += wheel_requirements(wheel, python)

    target = vendor / "pyodide"
    target.mkdir()
    package_files = {p["file_name"] for p in lock["packages"].values()}
    keep = {lock["packages"][name]["file_name"] for name in needed}
    for path in full.iterdir():
        wanted = path.name in keep or (
            path.name not in package_files and not PYODIDE_SKIP.search(path.name)
        )
        if wanted and path.name != "pyodide-lock.json":
            shutil.copy(path, target / path.name)
    lock["packages"] = {k: v for k, v in lock["packages"].items() if k in needed}
    (target / "pyodide-lock.json").write_text(json.dumps(lock))
    pyodide_wheels = [
        target / lock["packages"][name]["file_name"] for name in sorted(needed)
    ]
    print("Pyodide packages:", ", ".join(sorted(needed)))
    print("PyPI wheels:", ", ".join(w.name for _, w in downloaded))
    return (
        pyodide_wheels,
        sorted(wheels.glob("*.whl")),
        json.loads((full / "package.json").read_text()),
    )


def collect_licenses(out, pyodide, stlite, components):
    """Copy the license files of all bundled wheels and write a list of the components."""
    licenses = out / "licenses"
    licenses.mkdir()
    lines = [
        "# Third-party components",
        "",
        "This zip bundles the following components. License files that are part of the",
        "Python packages are in the folders next to this file.",
        "",
        "| Component | Version | License |",
        "| --- | --- | --- |",
    ]
    for name, version, license_name in components:
        lines.append(f"| {name} | {version} | {license_name} |")
    for wheel in [*pyodide, *stlite["wheels"]]:
        if not wheel.exists() or wheel.suffix != ".whl":
            continue
        metadata = wheel_metadata(wheel)
        license_name = (
            metadata.get("License-Expression")
            or metadata.get("License")
            or "see license files"
        ).splitlines()[0]
        lines.append(
            f"| {metadata['Name']} | {metadata['Version']} | {license_name[:60]} |"
        )
        with zipfile.ZipFile(wheel) as zf:
            for member in zf.namelist():
                parts = member.split("/")
                if (
                    ".dist-info" in parts[0]
                    and not member.endswith("/")
                    and LICENSE_FILE.search(parts[-1])
                ):
                    destination = licenses / wheel.name.rsplit("-", 4)[0] / parts[-1]
                    destination.parent.mkdir(exist_ok=True)
                    destination.write_bytes(zf.read(member))
    (licenses / "THIRD-PARTY.md").write_text("\n".join(lines) + "\n")


def make_index(out, html, wheels, requirements):
    html = re.sub(
        r"https://cdn\.jsdelivr\.net/npm/@stlite/browser@[0-9][^/]*/build/stlite\.(css|js)",
        r"./vendor/stlite/stlite.\1",
        html,
    )
    urls = [f'new URL("./vendor/wheels/{w.name}", location.href).href' for w in wheels]
    entries = ", ".join([json.dumps(r) for r in requirements] + urls)
    new, count = re.subn(
        r"requirements:\s*\[[^\]]*\],",
        f'requirements: [{entries}],\n          pyodideUrl: new URL("./vendor/pyodide/pyodide.mjs", location.href).href,',
        html,
    )
    if count != 1:
        sys.exit("index.html: could not find the requirements")
    (out / "index.html").write_text(new)


def main():
    name = "varlociraptor-inspect-local"
    base = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "dist"
    out = base / name
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    for item in ["LICENSE", "README.md", "src"]:
        source = ROOT / item
        if source.is_dir():
            shutil.copytree(
                source, out / item, ignore=shutil.ignore_patterns("__pycache__")
            )
        else:
            shutil.copy(source, out / item)
    vendor = out / "vendor"
    vendor.mkdir()

    html = read_index()
    version = stlite_version(html)
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        pyodide_version, stlite_wheels = vendor_stlite(tmp, vendor, version)
        python = "3.12"
        requirements = [r for w in stlite_wheels for r in wheel_requirements(w, python)]
        requirements += [Requirement(r) for r in app_requirements(html)]
        pyodide_wheels, pypi_wheels, pyodide_package = vendor_pyodide(
            tmp, vendor, pyodide_version, requirements
        )
        components = [
            ("stlite (@stlite/browser)", version, "Apache-2.0"),
            (
                "Pyodide",
                pyodide_version,
                pyodide_package.get(
                    "license", "see https://github.com/pyodide/pyodide"
                ),
            ),
        ]
        collect_licenses(
            out, pyodide_wheels + pypi_wheels, {"wheels": stlite_wheels}, components
        )
    make_index(out, html, pypi_wheels, app_requirements(html))

    archive = base / f"{name}.zip"
    with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED) as zf:
        for path in sorted(out.rglob("*")):
            if path.is_file():
                zf.write(path, Path(name) / path.relative_to(out))
    print(f"created {archive} ({archive.stat().st_size / 1e6:.0f} MB)")


if __name__ == "__main__":
    main()
