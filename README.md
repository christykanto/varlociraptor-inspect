## Usage

Paste your Varlociraptor VCF record into the text box. The visualization renders automatically once a valid record is detected.

## Direct URL Link Functionality

You can link directly to a visualization by encoding VCF data as URL parameters.

**Parameters:**
- `PROB_<event>` — Event probability in PHRED scale (e.g. `PROB_SOMATIC=2.5`)
- `AFD_<sample>` — Allele frequency distribution (e.g. `AFD_tumor=0.0=0.01,0.5=10.5`)
- `OBS_<sample>` — Observation string (e.g. `OBS_tumor=31Rv.p.+**..`)

**Example:**

https://varlociraptor.github.io/varlociraptor-inspect/?PROB_SOMATIC=2.5&PROB_GERMLINE=4.6&AFD_tumor=0.0%3D0.01%2C0.1%3D10.5&OBS_tumor=31Rv.p.%2B%2A%2A..

This will immediately render the visualizations without needing to paste any VCF data manually. Note the parameter values above are URL-encoded (e.g. `+` becomes `%2B`) — the app's own "Copy link to this record" button generates these automatically, so you don't need to encode anything by hand.

## Run locally (offline)

Each release has a zip file, `varlociraptor-inspect-local.zip`, that contains the app together with everything it needs to run. The visualizations work without an internet connection (also on the first start). Only the optional chat feature needs internet access, because it loads a language model from a CDN.

1. Download `varlociraptor-inspect-local.zip` from the [latest release](https://github.com/varlociraptor/varlociraptor-inspect/releases/latest) and unpack it.
2. Start a local web server in the unpacked folder:
   ```bash
   cd varlociraptor-inspect-local
   python3 -m http.server 8000
   ```
3. Open <http://localhost:8000> in your browser.

Opening `index.html` directly (a `file://` address) does not work, because browsers do not allow the app to load its files that way. Any other static web server works as well. The "shareable link" of a record then points to the local address.

The zip also contains the licenses of the bundled components (`licenses/`).

To build the zip yourself, run `python3 scripts/build_offline.py` (needs Python with the `packaging` package and internet access). It is written to `dist/`. The versions of stlite, Pyodide and all packages are taken from `index.html` and the requirements of stlite, so nothing has to be updated in the script.

## License

MIT, see [LICENSE](LICENSE).
