# Headless API

AutoDock-Vina PrepServer includes a versioned JSON API for scripted workspace creation, receptor intake, docking-box generation, receptor preparation, ligand upload, and package generation.

The API is additive. Existing browser routes under `/api/...` and the `/build` workflow remain unchanged.

## Route Table

| Method | Route | Purpose |
| --- | --- | --- |
| GET | `/api/v1/health` | Check service and API version. |
| GET | `/api/v1/examples` | List maintained copy/paste demo recipes. |
| GET | `/api/v1/examples/<slug>/script` | Serve a Bash demo script. |
| GET | `/api/v1/clients/headless_redock_bound_ligand.py` | Download the flag-driven command-line redocking client script. |
| GET | `/api/v1/clients/headless_redock_interactive.py` | Download the guided interactive command-line redocking client script. |
| POST | `/api/v1/workspaces` | Create or reuse a workspace. |
| GET | `/api/v1/workspaces/<jobname>` | Read workspace state. |
| GET | `/api/v1/workspaces/<jobname>/summary` | Read workflow status and artifact summary. |
| POST | `/api/v1/workspaces/<jobname>/receptors/upload` | Upload receptor file, ZIP, or folder-style multipart files. |
| POST | `/api/v1/workspaces/<jobname>/receptors/fetch` | Fetch a receptor from RCSB by PDB ID. |
| GET | `/api/v1/workspaces/<jobname>/receptors` | List receptors. |
| GET | `/api/v1/workspaces/<jobname>/hetatms` | List grouped HETATM ligand/heterogen instances and centroids. |
| POST | `/api/v1/workspaces/<jobname>/centers/resolve` | Compute a center without saving it. |
| POST | `/api/v1/workspaces/<jobname>/centers/save` | Compute and save a center to `vina_centers.csv`. |
| GET | `/api/v1/workspaces/<jobname>/centers` | List saved centers. |
| POST | `/api/v1/workspaces/<jobname>/prep/start` | Prepare and chemically validate receptor PDBQT files. |
| GET | `/api/v1/workspaces/<jobname>/prep/status` | Read receptor-prep status and log tail. |
| POST | `/api/v1/workspaces/<jobname>/ligands/upload` | Upload ligand file, ZIP, or folder-style multipart files. |
| POST | `/api/v1/workspaces/<jobname>/ligands/extract` | Extract a selected receptor HETATM instance into `Ligands/` as SDF. |
| GET | `/api/v1/workspaces/<jobname>/ligands` | List ligand files and upload metadata. |
| POST | `/api/v1/workspaces/<jobname>/build` | Build a portable or optional LSF package. |
| GET | `/api/v1/workspaces/<jobname>/artifacts` | List generated ZIP artifacts. |
| GET | `/api/v1/workspaces/<jobname>/download` | Download the latest or selected workspace artifact. |
| POST | `/api/v1/headless/package` | One-call headless receptor, center, bound-ligand extraction, prep, and package workflow. |

## Response Shape

Success:

```json
{"ok": true, "data": {}, "warnings": []}
```

Error:

```json
{"ok": false, "error": "machine_readable_error", "message": "Human-readable explanation.", "details": {}}
```

## Demo Script Library

List the maintained recipes and download a script directly from the API:

```bash
BASE="${BASE_URL:-https://autodockvina.com}"
curl -fsS "$BASE/api/v1/examples" | python -m json.tool
curl -fsSLo run_3eky_dr7_portable.sh "$BASE/api/v1/examples/3eky-dr7-portable/script"
bash run_3eky_dr7_portable.sh
```

Available recipes are:

- `3eky-dr7-portable`: fetch 3EKY, download the repository DR7 SDF, and build a portable package.
- `3eky-phase4-triton`: use DR7 as the docking-box center and the curated Phase 4 approved-drug library as the docking input. It prepares a Triton package by default; use `SUBMIT_JOBS=1 bash run_3eky_phase4_triton.sh` on Triton to submit ConfGen and a dependent Vina job.
- `3eky-local-ligands`: use a local SDF, SMI, CSV, or ZIP ligand input. Run it as `bash run_3eky_local_ligands.sh /path/to/ligands.sdf`.

## Workspace Lifecycle

Create a workspace:

```bash
curl -s -X POST "$BASE/api/v1/workspaces" \
  -H "Content-Type: application/json" \
  -d '{"workspace_name":"api-test","reuse":true}'
```

If `reuse` is true and the workspace exists, the existing workspace is returned. Otherwise a new workspace is created.

## Receptor Input

Fetch from RCSB:

```json
{"pdb_id": "3EKY", "chains": ["A"]}
```

Upload receptors with multipart form data:

- `mode=single`, `file=@receptor.pdb`
- `mode=zip`, `file=@Receptors.zip`
- `mode=folder`, repeated `files=@...`

The browser accepts `.pdb`, `.cif`, `.mmcif`, `.ent`, and `.pdbqt`. Headless center resolution supports PDB, ENT, PDBQT-like fixed-column coordinate records, and common mmCIF atom-site loops.

## HETATM Discovery

List candidate bound ligands and heterogens after receptor intake:

```bash
curl -s "$BASE/api/v1/workspaces/api-example/hetatms?receptor=9g94.cif" \
  | python -m json.tool
```

Water is hidden by default. Add `include_water=true` when water positions are relevant.

## Center Selection Modes

Explicit XYZ:

```json
{"method": "xyz", "receptor": "3eky.pdb", "center": [12.3, 45.6, 7.89], "size": 20}
```

Residue centroid:

```json
{"method": "residue", "receptor": "3eky.pdb", "chain": "A", "resi": "82", "resname": "GLU", "size": 20}
```

HETATM or ligand-instance centroid:

```json
{"method": "hetatm", "receptor": "3eky.pdb", "het": "DR7", "chain": "A", "resi": "100", "size": 20}
```

Accepted HETATM aliases are `het`, `hetatm`, `ligand`, and `resname`.

Atom-specific center:

```json
{"method": "atom", "receptor": "3eky.pdb", "record": "HETATM", "resname": "DR7", "chain": "A", "resi": "100", "atom_name": "C12"}
```

Selection object:

```json
{"method": "selection", "receptor": "3eky.pdb", "selection": {"record": "HETATM", "resname": "DR7", "chain": "A", "resi": "100"}}
```

`centers/resolve` computes without persistence. `centers/save` computes and writes the canonical `PDB_ID,X,Y,Z,SIZE` row used by the browser workflow and package builder.

## Ambiguity Handling

The resolver does not silently choose the first ligand instance. If a HETATM selector matches multiple ligand instances, the API returns `ambiguous_selection` with candidates. Provide `chain` and `resi` to disambiguate.

Zero-match selectors return `no_atoms_matched`.

## Bound Ligand Extraction

After uploading or fetching a receptor, a bound HETATM ligand instance can be reused as a ligand input:

```json
{"receptor": "3eky.pdb", "resname": "DR7", "chain": "A", "resi": "100"}
```

`ligands/extract` writes an SDF into `Ligands/`, marks ligand input as uploaded, and returns `ambiguous_selection` if the selector matches multiple HETATM instances. Open Babel must be available on the server for SDF conversion.

## One-Call Redocking Package

For a local deployment or the hosted site:

```bash
BASE="${BASE_URL:-https://autodockvina.com}"
```

Create a portable redocking package for RCSB entry `9G94`, using bound ligand `A1D73` from chain `A`, residue `101` as both the ligand input and docking-box center:

```bash
curl -s -X POST "$BASE/api/v1/headless/package" \
  -H "Content-Type: application/json" \
  -d '{
    "workspace_name": "9g94-redock",
    "reuse": true,
    "receptor": {"pdb_id": "9G94"},
    "bound_ligand": {"resname": "A1D73", "chain": "A", "resi": "101"},
    "center": {"method": "same_as_bound_ligand", "size": 20},
    "prep": {"remove_hets": "all", "remove_chains": ["B", "C"], "altloc": "collapse"},
    "package": {"package_mode": "portable", "poses_conf": 64, "poses_vina": 9}
  }' | python -m json.tool
```

The response includes `artifact.download_url`. Download it with that returned path:

```bash
curl -L -o 9g94-redock.zip "$BASE<artifact.download_url>"
```

For the guided interactive wrapper:

```bash
curl -fsSLo autodock-redock-interactive.py \
  "$BASE/api/v1/clients/headless_redock_interactive.py"

python autodock-redock-interactive.py
```

The interactive client asks for PDB ID, workspace, chain filters, docking center mode, package mode, download folder, and then lists non-water HETATM candidates with their centroids so you can choose the bound ligand.

Ligand input is a separate choice from docking center. The guided client can use:

- the selected bound HETATM ligand from the receptor
- the hosted ChEMBL Phase 4 approved-drug CSV
- the hosted ChEMBL Phase 2-or-higher CSV
- a local `.sdf`, `.smiles`, `.smi`, `.csv`, `.zip`, or folder of ligand files uploaded from the machine running the client
- ligands already uploaded into the selected workspace

You can also seed some answers and let the script ask only for the rest:

```bash
python autodock-redock-interactive.py \
  --base-url "$BASE" \
  --pdb-id 9G94 \
  --download-dir "$HOME/Docking"
```

Use a curated ligand library while keeping the HETATM as the docking center:

```bash
python autodock-redock-interactive.py \
  --base-url "$BASE" \
  --pdb-id 9G94 \
  --ligand A1D73 \
  --chain A \
  --resi 101 \
  --ligand-source phase4 \
  --download-dir "$HOME/Docking" \
  --yes
```

Upload your own ligand file, ZIP, or folder:

```bash
python autodock-redock-interactive.py \
  --base-url "$BASE" \
  --pdb-id 9G94 \
  --ligand A1D73 \
  --chain A \
  --resi 101 \
  --ligand-source local \
  --ligand-path "$HOME/ligands/my_ligands.sdf" \
  --download-dir "$HOME/Docking" \
  --yes
```

For the flag-driven wrapper:

```bash
curl -fsSLo autodock-redock-bound-ligand.py \
  "$BASE/api/v1/clients/headless_redock_bound_ligand.py"

python autodock-redock-bound-ligand.py \
  --base-url "$BASE" \
  --pdb-id 9G94 \
  --ligand A1D73 \
  --download-dir "$HOME/Docking"
```

In bash or zsh, you can run it without saving a local copy:

```bash
python <(curl -fsSL "$BASE/api/v1/clients/headless_redock_interactive.py")
```

Non-interactive server run with defaults for missing prompt values:

```bash
python <(curl -fsSL "$BASE/api/v1/clients/headless_redock_interactive.py") \
  --base-url "$BASE" \
  --pdb-id 9G94 \
  --ligand A1D73 \
  --chain A \
  --resi 101 \
  --download-dir "$HOME/Docking" \
  --yes
```

## Prep And Build

After centers are saved for every receptor:

```bash
curl -s -X POST "$BASE/api/v1/workspaces/$JOB/prep/start" \
  -H "Content-Type: application/json" \
  -d '{"remove_hets":["HOH"],"remove_chains":[],"altloc":"collapse","backend":"auto","fallback":"none"}'
```

`backend` accepts `auto` (Meeko first), `meeko`, `adt`, or `mgl`. A failed primary
preparer stops by default. Set `fallback` to `alternate` to try another installed
receptor-aware preparer, `repair_meeko` to rebuild missing atoms in existing residues,
protonate at `repair_ph` (default `7.4`), retry Meeko, then use a protonated,
Gasteiger-charged Open Babel compatibility export only if Meeko still fails, or
`openbabel` only for the same compatibility export. Every generated PDBQT is checked for nonzero charges,
plausible nitrogen types, and polar hydrogens; an invalid compatibility export is
rejected rather than returned for docking.

On the public Heroku service, repair of a large receptor is skipped to keep the web
dyno within its memory limit; `repair_meeko` therefore proceeds directly to the
same validated Open Babel compatibility step after Meeko fails. The response's
`preparations[].backend` field always identifies the backend that produced the output.

Poll:

```bash
curl -s "$BASE/api/v1/workspaces/$JOB/prep/status"
```

Build a portable package:

```json
{"package_mode": "portable", "poses_conf": 64, "poses_vina": 9}
```

Build Joey's legacy-compatible Miami LSF package:

```json
{"package_mode": "joey_lsf", "poses_conf": 64, "poses_vina": 9}
```

## Triton Build And Submit Walkthrough

Run this workflow from a Triton login node when you want the website API to prepare a docking project and Triton to execute it. `triton_lsf` is a fixed profile: LSF project `brd`, queue `normal`, 16 cores on one host, 48 hours for conformer generation, and 240 hours for Vina. Every generated job activates the verified `~/miniforge3/envs/vina_env` environment, which contains Python and Vina.

Build a project with the one-call endpoint, download it, and unpack it on Triton:

```bash
BASE="${BASE_URL:-https://autodockvina.com}"
curl -fsS -X POST "$BASE/api/v1/headless/package" -H "Content-Type: application/json" -d '{
  "workspace_name":"triton-9g94-redock",
  "receptor":{"pdb_id":"9G94"},
  "bound_ligand":{"resname":"A1D73","chain":"A","resi":"101"},
  "center":{"method":"same_as_bound_ligand","size":20},
  "ligand":{"source":"curated","library":"phase4"},
  "package":{"package_mode":"triton_lsf","poses_conf":64,"poses_vina":9}
}' > triton-build.json

ARTIFACT=$(python -c 'import json; print(json.load(open("triton-build.json"))["data"]["artifact"]["download_url"])')
curl -fL -o triton-9g94-redock.zip "$BASE$ARTIFACT"
mkdir triton-9g94-redock
unzip -q triton-9g94-redock.zip -d triton-9g94-redock
cd triton-9g94-redock/job
```

This example docks the bundled ChEMBL Phase 4 approved-drug library while using `A1D73` only as the docking-box center. Use `"library":"phase2"` for the ChEMBL Phase 2-or-higher library. To instead dock the receptor's bound ligand, omit the `ligand` object entirely.

The generated `run_confgen_job.lsf` and `run_vina_job.lsf` explicitly contain `#BSUB -P brd`, `#BSUB -q normal`, `#BSUB -n 16`, and `#BSUB -R "span[hosts=1]"`. The profile activates `vina_env`; only recreate it if you intentionally need a fresh environment. Submit the dependent stages in order:

```bash
bsub < run_confgen_job.lsf
bjobs -u "$USER"
# Submit after the conformer-generation job completes successfully.
bsub < run_vina_job.lsf
```

JARI/DockQ is intentionally separate from this Vina package workflow. On Triton use `jari-run` for model-level comparisons or `jari-run-single` for directed 1x1 comparisons; the latter requests one core per pair rather than reserving a 16-core node for a single-core task.

Build a custom LSF package for another cluster:

```json
{
  "package_mode": "custom_lsf",
  "queue": "general",
  "project": "",
  "workers": 16,
  "mem_per_core": 2000,
  "confgen_walltime": "48:00",
  "vina_walltime": "96:00",
  "lsf_email": "cluster-user@example.org",
  "python_command": "$(command -v python3 || command -v python)",
  "conda_sh": "/shared/miniconda3/etc/profile.d/conda.sh",
  "conda_env": "vina_env",
  "vina_path": "/shared/miniconda3/envs/vina_env/bin/vina",
  "setup_commands": "module load miniconda3"
}
```

## Security Note

This API follows the app's existing public/no-login behavior when public mode is enabled. Do not expose write/build endpoints publicly without deployment controls if abuse is a concern. Do not upload confidential structures or ligand libraries to public instances unless the deployment is configured for that use. Future public deployments should consider authentication, rate limiting, quotas, cleanup, and monitoring.

## Limitations

- No production queue system is introduced; prep currently follows the app's lightweight synchronous conversion behavior.
- One-call JSON packaging supports fetched or existing workspace receptors. Local ligand files still use the staged multipart upload endpoint or the example CLI wrapper.
- Authentication, rate limiting, and quotas are not implemented by this task.
