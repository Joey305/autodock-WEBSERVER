# ==============================
# app.py — AutoDock-Vina PrepServer (finalized: correct converted detection, status flow)
# ==============================
from __future__ import annotations

import os, sys, json, time, csv, subprocess, re, shutil, io, zipfile, uuid, stat, importlib.util
from pathlib import Path
from typing import Dict, Any, List, Tuple, Optional

from flask import (
    Flask, render_template, request, send_file, send_from_directory, jsonify, current_app, url_for
)
from flask_login import LoginManager, login_required

from models import db, User
from auth import auth_bp
from hpc_profiles import normalize_package_mode as normalize_hpc_package_mode, profile_for_mode
from lsf_templates import build_compacted_sdf_html_lsf, build_confgen_lsfs, build_pymol_lsf, build_vina_lsfs
from packager import (
    make_workspace, ensure_subdir, save_uploaded_zip,
    assemble_job_tree, zip_job_tree, fetch_pdb_and_prep, rename_centers_with_tags,
    save_uploaded_ligand_zip, save_uploaded_ligand_folder,
)
from campaigns import extract_package, inspect_package, build_campaign, safe_name as campaign_safe_name
from runner_templates import build_portable_runners
from center_resolver import (
    CenterResolutionError,
    filter_atoms,
    group_instances,
    instance_metadata,
    list_hetatm_instances_from_file,
    parse_pdb_atoms,
    resolve_center_from_file,
    resolve_xyz,
)
from analytics import attach as attach_analytics, begin_request as begin_analytics_request, browser_event as analytics_browser_event

try:
    import gemmi  # type: ignore
except Exception:
    gemmi = None

SITE_CONTACT_EMAIL = "jmschulz@med.miami.edu"
MAILTO_SUBJECT = "AutoDock-Vina PrepServer Question"
REPOSITORY_URL = "https://github.com/Joey305/autodock-WEBSERVER"
SCHURER_LAB_URL = "https://schurerlab.org"

API_DEMOS = {
    "3eky-dr7-portable": {
        "title": "3EKY + DR7 portable package",
        "description": "Fetch 3EKY chain A, use the documented XYZ docking box, download the repository DR7 ligand, and build a portable ZIP.",
        "package_mode": "portable",
        "ligand_source": "repository DR7.sdf",
        "script": "run_3eky_dr7_portable.sh",
    },
    "3eky-phase4-triton": {
        "title": "3EKY + approved-drug library on Triton",
        "description": "Use DR7 as the docking-box center, stage the curated ChEMBL Phase 4 approved-drug library, build a Triton 16-core package, and optionally submit it.",
        "package_mode": "triton_lsf",
        "ligand_source": "curated phase4",
        "script": "run_3eky_phase4_triton.sh",
    },
    "3eky-local-ligands": {
        "title": "3EKY + a local ligand file",
        "description": "Run the complete staged workflow with your own SDF, SMI, CSV, ZIP, or ligand folder and produce a portable package.",
        "package_mode": "portable",
        "ligand_source": "local upload",
        "script": "run_3eky_local_ligands.sh",
    },
}

TOOL_LINKS = [
    {
        "name": "Warhead Hunter",
        "url": "https://warheadhunter.com",
        "icon": "bi-crosshair",
        "role": "Solvent-exposed ligand atom and warhead/linker follow-up",
    },
    {
        "name": "PROTAC Builder",
        "url": "https://protacbuilder.com",
        "icon": "bi-diagram-3",
        "role": "Degrader design continuation and linker-recruiter-warhead assembly",
    },
    {
        "name": "E3 Ligandalyzer",
        "url": "https://e3ligandalyzer.com",
        "icon": "bi-bounding-box-circles",
        "role": "E3 recruiter and ligase-context exploration",
    },
    {
        "name": "V-LiSEMOD",
        "url": "https://vlisemod.com",
        "icon": "bi-grid",
        "role": "Viral ligand solvent-exposed moiety and PROTACability-style triage",
    },
    {
        "name": "Pymacs",
        "url": "https://github.com/schurerlab/Pymacs",
        "icon": "bi-github",
        "role": "Schürer Lab GitHub tool for molecular modeling and MD-related workflows",
    },
]

LAB_LINK = {
    "name": "Schürer Lab",
    "url": SCHURER_LAB_URL,
    "icon": "bi-flask",
    "role": "Laboratory context for the connected molecular design tool ecosystem",
}

CURATED_LIGAND_LIBRARY_MAP = {
    "phase4": {
        "filename": "chembl_phase4_approved_smiles.csv",
        "label": "ChEMBL Phase 4 approved drugs",
        "description": "Approved drugs in ChEMBL. Approval does not mean non-toxic in every setting or dose.",
    },
    "phase2": {
        "filename": "chembl_phase2_or_higher_smiles.csv",
        "label": "ChEMBL Phase 2 or higher compounds",
        "description": "Compounds that reached at least Phase 2 clinical testing. This does not mean they are non-toxic or safe for all uses.",
    },
}


def _env_bool(name: str, default: bool) -> bool:
    raw = os.getenv(name)
    if raw is None:
        return default
    return raw.strip().lower() in {"1", "true", "yes", "on"}


def normalize_package_mode(values, default_mode: str = "portable", lsf_enabled: bool = True) -> str:
    return normalize_hpc_package_mode(values, default_mode=default_mode, lsf_enabled=lsf_enabled)


def infer_ligand_workflow(ligand_info: Dict[str, Any]) -> tuple[str, str, Optional[str]]:
    upload_mode = ligand_info.get("upload_mode")
    filename = (ligand_info.get("filename") or "").strip()
    ext = Path(filename).suffix.lower()
    filetypes = ligand_info.get("filetypes") or []
    if upload_mode in {"zip", "folder"} and set(filetypes) == {".csv"} and ligand_info.get("accepted_count") == 1:
        accepted = ligand_info.get("accepted_files") or []
        csv_name = accepted[0] if accepted else filename
        return "1", "csv", None

    if upload_mode == "single" and ext == ".csv":
        return "1", "csv", None
    if upload_mode == "single" and ext == ".sdf":
        return "3", "sdf", f"Ligands/{Path(filename).name}"
    if upload_mode == "single" and ext in {".smiles", ".smi"}:
        return "2", "smiles", None
    if upload_mode == "extracted" and ext == ".sdf" and ligand_info.get("accepted_count") == 1:
        return "3", "sdf", f"Ligands/{Path(filename).name}"
    return "2", "sdf", None


STD_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "SEC", "PYL", "MSE",
}
STD_NT = {"A", "C", "G", "T", "U", "I", "DA", "DC", "DG", "DT", "DI", "RA", "RC", "RG", "RU"}
WATER_NAMES = {"HOH", "WAT", "H2O"}
COMMON_SUGARS = {"NAG", "BMA", "MAN", "GAL", "FUC", "NDG"}


def _is_true_het_residue(res, chain=None) -> bool:
    name = (res.name or "").strip().upper()
    if name in WATER_NAMES:
        return True
    et = getattr(res, "entity_type", None)
    if gemmi is not None and et in (gemmi.EntityType.NonPolymer, gemmi.EntityType.Water):
        return True
    if name in STD_AA or name in STD_NT:
        return False
    if name in COMMON_SUGARS:
        return True
    return getattr(res, "het_flag", " ") != " "


def _iter_atoms_with_altloc_policy(res, policy: str = "collapse"):
    if policy == "all":
        for atom in res:
            yield atom
        return
    groups = {}
    for atom in res:
        key = atom.name.strip()
        alt = getattr(atom, "altloc", "") or ""
        occ = getattr(atom, "occ", 1.0)
        prev = groups.get(key)
        if prev is None:
            groups[key] = (atom, alt, occ)
            continue
        _, prev_alt, prev_occ = prev
        better = (occ > prev_occ) or (occ == prev_occ and (alt or " ") < (prev_alt or " "))
        if better:
            groups[key] = (atom, alt, occ)
    for atom, _, _ in groups.values():
        yield atom


def _format_pdb_atom_name(atom_name: str) -> str:
    name = atom_name.strip()
    return name[:4] if len(name) >= 4 else f"{name:>4}"


def _derive_element(atom) -> str:
    try:
        elem = atom.element.name.strip()
        if elem and elem != "X":
            return elem
    except Exception:
        pass
    letters = "".join(ch for ch in (atom.name or "") if ch.isalpha())
    if not letters:
        return ""
    return letters[:2].title() if len(letters) >= 2 and letters[1].islower() else letters[0].upper()


def _pdb_safe_char(value: Any, default: str = " ") -> str:
    text = ("" if value is None else str(value))
    if not text or text == "\x00":
        return default
    ch = text[0]
    return default if ch == "\x00" else ch


def _normalize_resname_for_pdb(resname: str, is_het: bool) -> tuple[str, Optional[str]]:
    original = (resname or "").strip().upper()
    if not original:
        return "UNK", None
    if len(original) <= 3:
        return original, None
    alias = original[:3]
    return (alias, alias) if is_het else (alias, None)


def _write_receptor_pdb_snapshot(
    src_path: Path,
    dst_path: Path,
    remove_hets: Optional[List[str]] = None,
    remove_chains: Optional[List[str]] = None,
    remove_all_hets: bool = False,
    altloc_mode: str = "collapse",
) -> Dict[str, str]:
    if gemmi is None:
        raise RuntimeError(
            "mmCIF receptor support requires the Python package `gemmi`, which is not installed in this environment."
        )
    structure = gemmi.read_structure(str(src_path))
    remove_het_set = {item.strip().upper() for item in (remove_hets or []) if item.strip()}
    remove_chain_set = {item.strip().upper() for item in (remove_chains or []) if item.strip()}
    alias_map: Dict[str, str] = {}
    serial = 1
    lines: List[str] = []
    wrote_any = False

    for model in structure:
        for chain in model:
            chain_name = (chain.name or "").strip()
            chain_id = (chain_name[:1] if chain_name else "A").upper()
            if chain_id in remove_chain_set:
                continue
            chain_wrote = False
            last_resname, last_resseq, last_icode = "UNK", 0, " "
            for res in chain:
                orig_resname = (res.name or "").strip().upper()
                is_het = _is_true_het_residue(res, chain)
                if is_het and remove_all_hets:
                    continue
                if is_het and orig_resname in remove_het_set:
                    continue
                pdb_resname, alias = _normalize_resname_for_pdb(orig_resname, is_het)
                if alias:
                    alias_map[orig_resname] = alias
                try:
                    resseq = res.seqid.num
                    icode = _pdb_safe_char(getattr(res.seqid, "icode", ""), " ")
                except Exception:
                    resseq, icode = 0, " "
                record = "HETATM" if is_het else "ATOM  "
                for atom in _iter_atoms_with_altloc_policy(res, policy=altloc_mode):
                    x, y, z = atom.pos.x, atom.pos.y, atom.pos.z
                    occ = getattr(atom, "occ", 1.00)
                    bfac = getattr(atom, "b_iso", 0.00)
                    altloc = _pdb_safe_char(getattr(atom, "altloc", ""), " ")
                    atom_name = _format_pdb_atom_name(atom.name)
                    element = _derive_element(atom)
                    lines.append(
                        f"{record:<6}{serial:>5} "
                        f"{atom_name:<4}{altloc:1}"
                        f"{pdb_resname:>3} "
                        f"{chain_id:1}{resseq:>4}{icode:1}"
                        f"   "
                        f"{x:>8.3f}{y:>8.3f}{z:>8.3f}"
                        f"{occ:>6.2f}{bfac:>6.2f}"
                        f"          {element:>2}  "
                    )
                    serial += 1
                    wrote_any = True
                    chain_wrote = True
                    last_resname, last_resseq, last_icode = pdb_resname, resseq, icode
            if chain_wrote:
                lines.append(f"{'TER':<6}{serial:>5}      {last_resname:>3} {chain_id:1}{last_resseq:>4}{last_icode:1}")
                serial += 1
    lines.append("END")
    if not wrote_any:
        raise RuntimeError(f"No atoms written from {src_path.name} after filtering.")
    dst_path.parent.mkdir(parents=True, exist_ok=True)
    dst_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return alias_map


def _curated_ligand_source(library_key: str) -> Optional[Dict[str, Any]]:
    entry = CURATED_LIGAND_LIBRARY_MAP.get((library_key or "").strip().lower())
    if not entry:
        return None
    path = Path(current_app.static_folder or "static") / "data" / entry["filename"]
    if not path.exists():
        return None
    headers: List[str] = []
    try:
        with path.open("r", newline="", encoding="utf-8") as fh:
            reader = csv.reader(fh)
            headers = next(reader, []) or []
    except Exception:
        headers = []
    smiles_col = "canonical_smiles" if "canonical_smiles" in headers else ""
    id_candidates = ["pref_name", "molecule_chembl_id", "compound_id", "id", "name"]
    id_col = next((col for col in id_candidates if col in headers), "")
    return {
        "key": library_key.strip().lower(),
        "path": path,
        "headers": headers,
        "suggested_smiles_col": smiles_col,
        "suggested_id_col": id_col,
        **entry,
    }


def _csv_upload_metadata(lig_dir: Path, result: Dict[str, Any]) -> Dict[str, Any]:
    if not result.get("is_csv"):
        return {}
    accepted = result.get("accepted_files") or []
    if len(accepted) != 1:
        return {}
    csv_path = lig_dir / accepted[0]
    if not csv_path.exists():
        return {}
    try:
        with csv_path.open("r", newline="", encoding="utf-8") as fh:
            headers = next(csv.reader(fh), []) or []
    except Exception:
        headers = []
    smiles_col = "canonical_smiles" if "canonical_smiles" in headers else ""
    id_candidates = ["pref_name", "molecule_chembl_id", "compound_id", "id", "name"]
    id_col = next((col for col in id_candidates if col in headers), "")
    return {
        "headers": headers,
        "suggested_smiles_col": smiles_col,
        "suggested_id_col": id_col,
    }

# ---------- Config ----------
class Config:
    SECRET_KEY = os.getenv("PORTAL_SECRET", "dev-secret-change-me")
    SQLALCHEMY_DATABASE_URI = os.getenv("PORTAL_DB", "sqlite:///portal.db")
    SQLALCHEMY_TRACK_MODIFICATIONS = False
    TMP_ROOT = os.getenv("PORTAL_TMP", "/tmp/autodock_prep")
    MAX_RECEPTORS = int(os.getenv("PORTAL_MAX_RECEPTORS", "5"))
    DEFAULT_ENV_LINE = os.getenv("PORTAL_ENV_LINE", "")
    PUBLIC_EMAIL = os.getenv("PORTAL_PUBLIC_EMAIL", "public@autodock.local")
    PUBLIC_MODE = _env_bool("PUBLIC_MODE", True)
    ENABLE_AUTH = _env_bool("ENABLE_AUTH", False)
    ENABLE_LSF_PACKAGE = _env_bool("ENABLE_LSF_PACKAGE", True)
    DEFAULT_PACKAGE_MODE = os.getenv("DEFAULT_PACKAGE_MODE", "portable").strip().lower() or "portable"
    RESULTS_ZIP_MAX_BYTES = int(os.getenv("RESULTS_ZIP_MAX_BYTES", str(50 * 1024 * 1024)))
    RESULTS_ZIP_MAX_UNCOMPRESSED_BYTES = int(os.getenv("RESULTS_ZIP_MAX_UNCOMPRESSED_BYTES", str(300 * 1024 * 1024)))
    RESULTS_ZIP_MAX_FILES = int(os.getenv("RESULTS_ZIP_MAX_FILES", "2000"))
    CAMPAIGN_UPLOAD_MAX_BYTES = int(os.getenv("CAMPAIGN_UPLOAD_MAX_BYTES", str(2 * 1024 * 1024 * 1024)))


class PublicUser:
    """Minimal compatibility user used when the app runs without login."""

    is_authenticated = True
    is_active = True
    is_anonymous = False
    is_public = True
    role = "public"

    def __init__(self):
        self.email = os.getenv("PORTAL_PUBLIC_EMAIL", "public@autodock.local")
        self.id = None

    def get_id(self):
        return None

login_manager = LoginManager()
login_manager.anonymous_user = PublicUser

APP_ROOT = Path(__file__).resolve().parent

def create_app() -> Flask:
    app = Flask(__name__)
    app.config.from_object(Config)
    Path(app.config["TMP_ROOT"]).mkdir(parents=True, exist_ok=True)

    db.init_app(app)
    with app.app_context():
        db.create_all()

    login_manager.init_app(app)

    @app.before_request
    def _begin_aggregate_analytics():
        # A monotonic timestamp supports coarse elapsed-time buckets only.
        # It is never persisted directly and never reads a scientific request.
        begin_analytics_request()

    @app.after_request
    def _aggregate_analytics(response):
        try:
            return attach_analytics(response)
        except Exception:
            # Telemetry must never affect a preparation, download, or API job.
            return response

    @app.post("/api/analytics/event")
    def analytics_event():
        # This endpoint consumes only the allow-listed event label and feature.
        # It never reads or relays form data, uploaded files, or scientific input.
        accepted = analytics_browser_event(request.get_json(silent=True))
        return jsonify({"ok": accepted}), 202 if accepted else 400

    @login_manager.user_loader
    def _load(uid):
        return db.session.get(User, int(uid))

    app.register_blueprint(auth_bp)

    def _public_email() -> str:
        return current_app.config["PUBLIC_EMAIL"]

    def _public_name() -> str:
        return _public_email().split("@")[0] or "public"

    @app.context_processor
    def inject_site_links():
        mailto = f"mailto:{SITE_CONTACT_EMAIL}?subject={MAILTO_SUBJECT.replace(' ', '%20')}"
        nav_links = [
            {"name": "Home", "endpoint": "home"},
            {"name": "Build", "endpoint": "build"},
            {"name": "Docking campaign", "endpoint": "docking_campaign"},
            {"name": "Results", "endpoint": "results"},
            {"name": "Workflow", "endpoint": "workflow"},
            {"name": "About", "endpoint": "about"},
            {"name": "Docs", "endpoint": "documentation"},
            {"name": "GitHub", "url": REPOSITORY_URL, "external": True},
        ]
        return {
            "contact_email": SITE_CONTACT_EMAIL,
            "contact_mailto": mailto,
            "repository_url": REPOSITORY_URL,
            "tool_links": TOOL_LINKS,
            "lab_link": LAB_LINK,
            "ecosystem_links": [*TOOL_LINKS, LAB_LINK],
            "nav_links": nav_links,
            "public_mode": current_app.config.get("PUBLIC_MODE", True),
            "analytics_enabled": os.environ.get("AUTODOCK_ANALYTICS_ENABLED", "").lower() in {"1", "true", "yes", "on"},
        }

    def _resolve_casefold_path(base_dir: Path, relative_path: Path) -> Optional[Path]:
        current = base_dir
        if not current.exists():
            return None
        for part in relative_path.parts:
            exact = current / part
            if exact.exists():
                current = exact
                continue
            try:
                children = {child.name.lower(): child for child in current.iterdir()}
            except Exception:
                return None
            match = children.get(part.lower())
            if match is None:
                return None
            current = match
        return current.resolve()

    def _resolve_workspace_file(ws: Path, rel: str) -> Optional[Path]:
        rel_path = Path(rel)
        if rel_path.is_absolute() or ".." in rel_path.parts:
            return None

        first = rel_path.parts[0] if rel_path.parts else ""
        remainder = Path(*rel_path.parts[1:]) if len(rel_path.parts) > 1 else Path()
        candidate_dirs: List[Path] = []

        if first == "Receptors":
            for name in ("Receptors", "Receptors_PDB", "Receptors_PDBQT", "Receptors_PDBQT_Converted"):
                candidate_dirs.append(ws / name)
        elif first:
            candidate_dirs.append(ws / first)
        else:
            candidate_dirs.append(ws)

        for base_dir in candidate_dirs:
            resolved = _resolve_casefold_path(base_dir, remainder)
            if resolved and str(resolved).startswith(str(ws.resolve())) and resolved.exists():
                return resolved

        resolved = _resolve_casefold_path(ws, rel_path)
        if resolved and str(resolved).startswith(str(ws.resolve())) and resolved.exists():
            return resolved
        return None

    def _ensure_receptor_pdb_snapshot(ws: Path, receptor_rel: str, *, altloc_mode: str = "collapse") -> Path:
        rel_path = Path(receptor_rel)
        stem = rel_path.stem
        src = _resolve_workspace_file(ws, receptor_rel)
        if src is None and rel_path.suffix.lower() == ".pdb":
            for ext in (".cif", ".mmcif"):
                candidate = _resolve_workspace_file(ws, str(Path("Receptors") / f"{stem}{ext}"))
                if candidate is not None:
                    src = candidate
                    break
        if src is None:
            raise FileNotFoundError(f"Receptor source not found for {receptor_rel}")
        if src.suffix.lower() not in {".cif", ".mmcif"}:
            return src
        dst = ensure_subdir(ws, "Receptors_PDB") / f"{stem}.pdb"
        if dst.exists() and dst.stat().st_mtime >= src.stat().st_mtime:
            return dst
        alias_map = _write_receptor_pdb_snapshot(src, dst, altloc_mode=altloc_mode)
        if alias_map:
            dst.with_suffix(".aliases.json").write_text(json.dumps(alias_map, indent=2, sort_keys=True), encoding="utf-8")
        return dst

    def _path_within(base: Path, candidate: Path) -> bool:
        try:
            candidate.resolve().relative_to(base.resolve())
            return True
        except Exception:
            return False

    def _results_zip_member_path(name: str) -> Optional[Path]:
        normalized = (name or "").replace("\\", "/")
        if not normalized or normalized.startswith("/"):
            return None
        cleaned = normalized.rstrip("/")
        if not cleaned:
            return None
        rel = Path(cleaned)
        if rel.is_absolute() or any(part in {"", ".", ".."} for part in rel.parts):
            return None
        if rel.parts and rel.parts[0].endswith(":"):
            return None
        return rel

    def _is_zip_symlink(info: zipfile.ZipInfo) -> bool:
        mode = (info.external_attr >> 16) & 0xFFFF
        return bool(mode and stat.S_ISLNK(mode))

    def _valid_results_manifest(manifest_path: Path) -> Optional[Dict[str, Any]]:
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        except Exception:
            return None
        if not isinstance(manifest, dict) or not isinstance(manifest.get("entries"), list):
            return None
        valid_entries = 0
        for entry in manifest.get("entries", []):
            if not isinstance(entry, dict):
                continue
            viewer_rel = str(entry.get("viewer_file") or "").replace("\\", "/").strip()
            rel = _results_zip_member_path(viewer_rel)
            if rel is None or rel.suffix.lower() not in {".html", ".htm"}:
                continue
            viewer_path = (manifest_path.parent / rel).resolve()
            if _path_within(manifest_path.parent, viewer_path) and viewer_path.is_file():
                valid_entries += 1
        if valid_entries <= 0:
            return None
        manifest["_validated_viewer_count"] = valid_entries
        return manifest

    def _extract_results_zip(file_storage, ws: Path) -> Tuple[Path, Dict[str, Any]]:
        max_bytes = int(current_app.config["RESULTS_ZIP_MAX_BYTES"])
        payload = file_storage.stream.read(max_bytes + 1)
        if len(payload) > max_bytes:
            raise ValueError(f"ZIP exceeds the {max_bytes // (1024 * 1024)} MB upload limit.")
        if not payload:
            raise ValueError("The uploaded ZIP is empty.")

        try:
            zf = zipfile.ZipFile(io.BytesIO(payload))
        except zipfile.BadZipFile as exc:
            raise ValueError("The uploaded file is not a valid ZIP archive.") from exc

        with zf:
            all_infos = zf.infolist()
            for info in all_infos:
                if _results_zip_member_path(info.filename) is None:
                    raise ValueError(f"Unsafe ZIP path: {info.filename}")
                if _is_zip_symlink(info):
                    raise ValueError(f"Symlinks are not allowed in visualization ZIPs: {info.filename}")

            infos = [info for info in all_infos if not info.is_dir()]
            if len(infos) > int(current_app.config["RESULTS_ZIP_MAX_FILES"]):
                raise ValueError("The visualization ZIP contains too many files.")
            total_uncompressed = sum(max(0, int(info.file_size)) for info in infos)
            if total_uncompressed > int(current_app.config["RESULTS_ZIP_MAX_UNCOMPRESSED_BYTES"]):
                raise ValueError("The visualization ZIP is too large after extraction.")

            extracted = 0
            for info in infos:
                rel = _results_zip_member_path(info.filename)
                if rel is None:
                    raise ValueError(f"Unsafe ZIP path: {info.filename}")
                if any(part in {"__MACOSX", ".DS_Store"} or part.startswith("._") for part in rel.parts):
                    continue
                target = (ws / rel).resolve()
                if not _path_within(ws, target):
                    raise ValueError(f"Unsafe ZIP path: {info.filename}")
                target.parent.mkdir(parents=True, exist_ok=True)
                with zf.open(info, "r") as src, target.open("wb") as dst:
                    shutil.copyfileobj(src, dst, length=1024 * 1024)
                extracted += 1

        if extracted <= 0:
            raise ValueError("The ZIP did not contain any usable visualization files.")

        candidates: List[Tuple[Path, Dict[str, Any]]] = []
        for manifest_path in ws.rglob("manifest.json"):
            if not manifest_path.is_file():
                continue
            manifest = _valid_results_manifest(manifest_path)
            if manifest is not None:
                candidates.append((manifest_path.resolve(), manifest))
        if not candidates:
            raise ValueError("No valid visualization manifest.json with matching viewer HTML files was found.")
        if len(candidates) > 1:
            raise ValueError("The ZIP contains multiple visualization projects. Upload one project ZIP at a time.")
        return candidates[0]

    # ---------- PAGES ----------
    @app.get("/robots.txt")
    def robots_txt():
        return send_from_directory(app.static_folder, "robots.txt", mimetype="text/plain")

    @app.get("/sitemap.xml")
    def sitemap_xml():
        return send_from_directory(app.static_folder, "sitemap.xml", mimetype="application/xml")

    @app.get("/llms.txt")
    def llms_txt():
        return send_from_directory(app.static_folder, "llms.txt", mimetype="text/markdown")

    @app.get("/llms-full.txt")
    def llms_full_txt():
        return send_from_directory(app.static_folder, "llms-full.txt", mimetype="text/markdown")

    @app.get("/")
    def home():
        return render_template("home.html")

    @app.get("/build")
    def build():
        return render_template(
            "build.html",
            max_receptors=app.config["MAX_RECEPTORS"],
            enable_lsf_package=app.config["ENABLE_LSF_PACKAGE"],
            default_package_mode=normalize_package_mode(
                {},
                default_mode=app.config["DEFAULT_PACKAGE_MODE"],
                lsf_enabled=app.config["ENABLE_LSF_PACKAGE"],
            ),
        )

    @app.get("/docking")
    @login_required
    def docking_campaign():
        return render_template("docking_campaign.html")

    @app.get("/about")
    def about():
        return render_template("about.html")

    @app.get("/citation")
    def citation():
        return render_template("citation.html")

    @app.get("/workflow")
    def workflow():
        return render_template("workflow.html")

    @app.get("/results")
    def results():
        return render_template("results.html", example_project_url=url_for("docking_visualization_example"))

    @app.get("/modules")
    def modules():
        return render_template("modules.html")

    @app.get("/documentation")
    def documentation():
        return render_template("documentation.html")

    @app.get("/local-docking")
    def local_docking():
        return render_template("local_docking.html")

    @app.get("/README.md")
    def readme_markdown():
        return send_file(APP_ROOT / "README.md", mimetype="text/markdown")

    @app.get("/api/v1/clients/headless_redock_bound_ligand.py")
    def api_v1_client_headless_redock_bound_ligand():
        script_path = APP_ROOT / "docs" / "examples" / "headless_redock_bound_ligand.py"
        if not script_path.exists():
            return ("client script not found", 404)
        return send_file(
            script_path,
            mimetype="text/x-python; charset=utf-8",
            as_attachment=False,
            download_name="autodock-redock-bound-ligand.py",
        )

    @app.get("/api/v1/clients/headless_redock_interactive.py")
    def api_v1_client_headless_redock_interactive():
        script_path = APP_ROOT / "docs" / "examples" / "headless_redock_interactive.py"
        if not script_path.exists():
            return ("client script not found", 404)
        return send_file(
            script_path,
            mimetype="text/x-python; charset=utf-8",
            as_attachment=False,
            download_name="autodock-redock-interactive.py",
        )

    @app.get("/contact")
    def contact():
        return render_template(
            "contact.html",
            repository_url=REPOSITORY_URL
        )
    
    @app.get("/docking-preparation-problems")
    def docking_problems():
        return render_template("docking_problems.html")

    @app.get("/open-source")
    def open_source():
        return render_template("open_source.html")

    @app.get("/api")
    def api_docs():
        return render_template("api.html")

    @app.get("/troubleshooting")
    def troubleshooting():
        return render_template("troubleshooting.html")

    @app.get("/viz/project")
    @login_required
    def docking_visualization_project():
        jobname = request.args.get("jobname", "").strip()
        rel = request.args.get("rel", "").strip()
        if not jobname or not rel:
            return ("missing jobname or rel", 400)
        ws = _ws(jobname)
        if not ws.exists():
            return ("workspace missing", 404)
        manifest_path = _resolve_workspace_file(ws, rel)
        if manifest_path is None or manifest_path.name != "manifest.json":
            return ("manifest not found", 404)
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        except Exception:
            return ("manifest is invalid", 400)

        entries = []
        raw_entries = manifest.get("entries", [])
        for idx, entry in enumerate(raw_entries):
            viewer_rel = (entry.get("viewer_file") or "").strip()
            viewer_path = _resolve_workspace_file(ws, str(Path(rel).parent / viewer_rel))
            if viewer_path is None or not _path_within(ws, viewer_path):
                continue
            entries.append(
                {
                    **entry,
                    "entry_index": idx,
                    "viewer_url": url_for(
                        "docking_visualization_file",
                        jobname=jobname,
                        rel=str((Path(rel).parent / viewer_rel).as_posix()),
                    ),
                    "project_view_url": url_for(
                        "docking_visualization_project",
                        jobname=jobname,
                        rel=rel,
                        entry=idx,
                        view="full",
                    ),
                }
            )
        selected_index = request.args.get("entry", default=0, type=int)
        if not entries:
            selected_index = 0
        else:
            selected_index = max(0, min(selected_index, len(entries) - 1))
        standalone_mode = request.args.get("view", "").strip().lower() == "full"
        selected_entry = entries[selected_index] if entries else None
        return render_template(
            "docking_visualization_project.html",
            manifest=manifest,
            entries=entries,
            selected_entry=selected_entry,
            selected_index=selected_index,
            standalone_mode=standalone_mode,
        )

    @app.get("/viz/example")
    def docking_visualization_example():
        example_root = Path(current_app.static_folder or "static") / "data" / "examples" / "dr7"
        manifest_path = example_root / "Docking_HTML_Viz_Project" / "manifest.json"
        if not manifest_path.exists():
            return ("example manifest not found", 404)
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        except Exception:
            return ("example manifest is invalid", 400)

        base_dir = manifest_path.parent
        entries = []
        raw_entries = manifest.get("entries", [])
        for idx, entry in enumerate(raw_entries):
            viewer_rel = (entry.get("viewer_file") or "").strip()
            if not viewer_rel:
                continue
            viewer_path = (base_dir / viewer_rel).resolve()
            try:
                viewer_path.relative_to(base_dir.resolve())
            except ValueError:
                continue
            if not viewer_path.exists():
                continue
            viewer_static_rel = viewer_path.relative_to(Path(current_app.static_folder or "static")).as_posix()
            entries.append(
                {
                    **entry,
                    "entry_index": idx,
                    "viewer_url": url_for("static", filename=viewer_static_rel),
                    "project_view_url": url_for(
                        "docking_visualization_example",
                        entry=idx,
                        view="full",
                    ),
                }
            )
        selected_index = request.args.get("entry", default=0, type=int)
        if not entries:
            selected_index = 0
        else:
            selected_index = max(0, min(selected_index, len(entries) - 1))
        standalone_mode = request.args.get("view", "").strip().lower() == "full"
        selected_entry = entries[selected_index] if entries else None
        return render_template(
            "docking_visualization_project.html",
            manifest=manifest,
            entries=entries,
            selected_entry=selected_entry,
            selected_index=selected_index,
            standalone_mode=standalone_mode,
        )
    

    # ---------- STATE HELPERS ----------
    def _ws(jobname: str) -> Path:
        return Path(current_app.config["TMP_ROOT"]) / jobname

    def _load_state(ws: Path) -> Dict[str, Any]:
        s = ws / "_state.json"
        if not s.exists():
            return {"receptors": [], "centers_csv": "vina_centers.csv",
                    "ligands_uploaded": False, "ligand_info": {}, "prep_job": None}
        return json.loads(s.read_text())

    def _save_state(ws: Path, obj: Dict[str, Any]):
        (ws / "_state.json").write_text(json.dumps(obj, indent=2))

    @app.post("/api/results/upload")
    @login_required
    def api_results_upload():
        uploaded = request.files.get("project_zip")
        if uploaded is None or not (uploaded.filename or "").strip():
            return jsonify({"ok": False, "error": "missing_file", "message": "Choose a visualization ZIP to upload."}), 400
        original_name = Path(uploaded.filename).name
        if Path(original_name).suffix.lower() != ".zip":
            return jsonify({"ok": False, "error": "bad_file_type", "message": "Visualization uploads must be .zip files."}), 400

        stem = re.sub(r"[^A-Za-z0-9._-]+", "-", Path(original_name).stem).strip(".-_") or "visualization"
        jobname = f"viz-{time.strftime('%Y%m%d-%H%M%S')}-{stem[:28]}-{uuid.uuid4().hex[:8]}"
        ws = _ws(jobname)
        ws.mkdir(parents=True, exist_ok=False)
        try:
            manifest_path, manifest = _extract_results_zip(uploaded, ws)
        except ValueError as exc:
            shutil.rmtree(ws, ignore_errors=True)
            return jsonify({"ok": False, "error": "invalid_visualization_zip", "message": str(exc)}), 400
        except Exception:
            shutil.rmtree(ws, ignore_errors=True)
            current_app.logger.exception("Visualization ZIP upload failed")
            return jsonify({"ok": False, "error": "upload_failed", "message": "The visualization ZIP could not be processed."}), 500

        rel = manifest_path.relative_to(ws.resolve()).as_posix()
        project_url = url_for("docking_visualization_project", jobname=jobname, rel=rel)
        return jsonify({
            "ok": True,
            "jobname": jobname,
            "manifest": rel,
            "project_url": project_url,
            "project_name": manifest.get("project_name") or manifest_path.parent.name,
            "entry_count": int(manifest.get("_validated_viewer_count") or manifest.get("entry_count") or 0),
        })

    def _safe_ligand_filename_stem(value: str) -> str:
        stem = re.sub(r"[^A-Za-z0-9._-]+", "_", (value or "").strip()).strip("._")
        return stem or "ligand"

    def _unique_ligand_path(lig_dir: Path, requested_name: str) -> Path:
        requested = Path(requested_name).name
        stem = _safe_ligand_filename_stem(Path(requested).stem)
        suffix = Path(requested).suffix.lower() or ".sdf"
        if suffix != ".sdf":
            suffix = ".sdf"
        candidate = lig_dir / f"{stem}{suffix}"
        counter = 2
        while candidate.exists():
            candidate = lig_dir / f"{stem}_{counter:03d}{suffix}"
            counter += 1
        return candidate

    def _write_atoms_as_pdb(atoms, out_path: Path) -> None:
        lines = []
        for serial, atom in enumerate(atoms, start=1):
            record = (atom.record or "HETATM").ljust(6)[:6]
            atom_name = (atom.atom_name or "X").strip()[:4]
            atom_field = f" {atom_name:<3}" if len(atom_name) < 4 else f"{atom_name:<4}"
            resname = (atom.resname or "LIG").strip().upper()[:3].rjust(3)
            chain = (atom.chain or "A").strip()[:1] or "A"
            try:
                resi = int(str(atom.resi).strip() or "1")
            except Exception:
                resi = 1
            icode = (atom.insertion_code or " ").strip()[:1] or " "
            element = (atom.element or atom.atom_name or "X").strip()
            element = re.sub(r"[^A-Za-z]", "", element).upper()[:2].rjust(2) or " X"
            lines.append(
                f"{record}{serial:5d} {atom_field} {resname} {chain}{resi:4d}{icode}"
                f"   {atom.x:8.3f}{atom.y:8.3f}{atom.z:8.3f}"
                f"  1.00 20.00          {element}  "
            )
        lines.append("END")
        out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    def _ligand_files_metadata(lig_dir: Path, upload_mode: str, filename: str, source: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
        supported = {".sdf", ".smiles", ".smi", ".csv"}
        files = [p for p in sorted(lig_dir.rglob("*")) if p.is_file() and p.suffix.lower() in supported]
        accepted_files = [p.relative_to(lig_dir).as_posix() for p in files]
        filetypes = sorted({p.suffix.lower() for p in files})
        return {
            "upload_mode": upload_mode,
            "filename": filename,
            "accepted_files": accepted_files,
            "accepted_count": len(accepted_files),
            "ignored_files": [],
            "warnings": [],
            "is_csv": filetypes == [".csv"] and len(accepted_files) == 1,
            "filetypes": filetypes,
            "ligands_root": str(lig_dir),
            **({"source": source} if source else {}),
        }

    def _extract_bound_ligand_sdf(ws: Path, rel: str, selection: Dict[str, Any], requested_name: str = "") -> Dict[str, Any]:
        src = _resolve_workspace_file(ws, rel)
        if src is None:
            raise CenterResolutionError("receptor_not_found", "A matching receptor file was not found in the workspace.", {"receptor": rel}, 404)

        resname = (selection.get("resname") or selection.get("het") or selection.get("ligand") or "").strip().upper()
        chain = (selection.get("chain") or "").strip().upper()
        resi = (selection.get("resi") or "").strip()
        icode = (selection.get("insertion_code") or selection.get("icode") or "").strip().upper()
        if not resname:
            raise CenterResolutionError("bad_request", "Choose a HETATM ligand before extracting.", status_code=400)

        atoms = parse_pdb_atoms(src)
        selected = filter_atoms(
            atoms,
            {
                "record": "HETATM",
                "resname": resname,
                "chain": chain,
                "resi": resi,
                "insertion_code": icode,
            },
        )
        if not selected:
            raise CenterResolutionError(
                "no_atoms_matched",
                f"No HETATM atoms matched {resname} in receptor {Path(rel).name}.",
                {"receptor": rel, "resname": resname, "chain": chain, "resi": resi, "insertion_code": icode},
                404,
            )

        groups = group_instances(selected)
        if len(groups) > 1:
            candidates = [{**instance_metadata(group_atoms), "atom_count": len(group_atoms)} for group_atoms in groups.values()]
            raise CenterResolutionError(
                "ambiguous_selection",
                "Multiple ligand instances matched. Select a specific chain and residue number.",
                {"candidates": sorted(candidates, key=lambda c: (c.get("resname", ""), c.get("chain", ""), c.get("resi", "")))},
                400,
            )

        lig_dir = ensure_subdir(ws, "Ligands")
        target_name = requested_name or f"{resname}.sdf"
        target_path = _unique_ligand_path(lig_dir, target_name)
        tmp_pdb = ws / f".{target_path.stem}_extracted_ligand.pdb"
        _write_atoms_as_pdb(selected, tmp_pdb)

        cmd = ["obabel", "-ipdb", str(tmp_pdb), "-osdf", "-O", str(target_path)]
        try:
            result = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        except FileNotFoundError as exc:
            tmp_pdb.unlink(missing_ok=True)
            raise CenterResolutionError(
                "obabel_missing",
                "Open Babel CLI executable `obabel` is required to extract a bound ligand as SDF.",
                {"cmd": cmd},
                500,
            ) from exc
        except Exception as exc:
            raise CenterResolutionError(
                "ligand_extraction_failed",
                "Open Babel execution failed unexpectedly while extracting the bound ligand.",
                {"cmd": cmd, "exception": str(exc)},
                500,
            ) from exc
        finally:
            tmp_pdb.unlink(missing_ok=True)

        if result.returncode != 0 or not target_path.exists() or target_path.stat().st_size == 0:
            raise CenterResolutionError(
                "ligand_extraction_failed",
                "Open Babel could not convert the selected bound ligand to SDF.",
                {"cmd": cmd, "returncode": result.returncode, "stdout": result.stdout[-1000:], "stderr": result.stderr[-1000:]},
                500,
            )

        metadata = instance_metadata(selected)
        source = {
            "type": "bound_hetatm",
            "receptor": rel,
            "resname": metadata.get("resname", resname),
            "chain": metadata.get("chain", chain),
            "resi": metadata.get("resi", resi),
            "insertion_code": metadata.get("insertion_code", icode),
            "atom_count": len(selected),
        }
        return {
            "target_path": str(target_path),
            "target_rel": f"Ligands/{target_path.name}",
            "target_name": target_path.name,
            "source": source,
            "atom_count": len(selected),
        }

    # ---------- CENTERS CSV HELPERS (now canonical: PDB_ID,X,Y,Z,SIZE) ----------
    def _centers_csv_path(ws: Path, st: Dict[str, Any]) -> Path:
        """
        Ensure a centers CSV exists. Canonical headers are:
            PDB_ID,X,Y,Z,SIZE
        """
        name = st.get("centers_csv") or "vina_centers.csv"
        p = ws / name
        if not p.exists():
            with p.open("w", newline="") as f:
                csv.writer(f).writerow(["PDB_ID", "X", "Y", "Z", "SIZE"])
        return p

    def _read_centers(ws: Path, st: Dict[str, Any]) -> Dict[str, Tuple[float, float, float, float]]:
        """
        Read centers as a dict: {PDB_ID: (X,Y,Z,SIZE)}.
        Accepts either the new schema (PDB_ID,X,Y,Z,SIZE) or the legacy schema
        (receptor_pdbqt, center_x, center_y, center_z, size).
        """
        p = _centers_csv_path(ws, st)
        out: Dict[str, Tuple[float, float, float, float]] = {}
        with p.open() as f:
            r = csv.DictReader(f)
            # Normalize header names
            fields = { (h or "").strip().upper(): h for h in (r.fieldnames or []) }

            has_new = all(k in fields for k in ("PDB_ID","X","Y","Z"))
            has_old = all(k in fields for k in ("RECEPTOR_PDBQT","CENTER_X","CENTER_Y","CENTER_Z"))

            for row in r:
                try:
                    if has_new:
                        key = row.get(fields["PDB_ID"], "").strip()
                        x = float(row.get(fields["X"], "0"))
                        y = float(row.get(fields["Y"], "0"))
                        z = float(row.get(fields["Z"], "0"))
                        s = float(row.get(fields.get("SIZE","SIZE"), row.get("SIZE", "20") ))
                    elif has_old:
                        key = row.get(fields["RECEPTOR_PDBQT"], "").strip()
                        x = float(row.get(fields["CENTER_X"], "0"))
                        y = float(row.get(fields["CENTER_Y"], "0"))
                        z = float(row.get(fields["CENTER_Z"], "0"))
                        s = float(row.get(fields.get("SIZE","SIZE"), row.get("size", "20")))
                    else:
                        # Unknown schema; skip row
                        continue
                    if key:
                        out[key] = (x, y, z, s)
                except Exception:
                    continue
        return out

    def _write_centers(ws: Path, st: Dict[str, Any], mapping: Dict[str, Tuple[float, float, float, float]]):
        """
        Write centers using the canonical schema: PDB_ID,X,Y,Z,SIZE
        """
        p = _centers_csv_path(ws, st)
        with p.open("w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["PDB_ID", "X", "Y", "Z", "SIZE"])
            for k, (x, y, z, s) in mapping.items():
                w.writerow([k, x, y, z, s])

    def _upsert_center_row(ws: Path, st: Dict[str, Any], receptor_pdbqt: str,
                           center: Tuple[float, float, float], size: float):
        """
        Upsert by PDB_ID (we use the PDBQT filename key). Always writes canonical schema.
        """
        mapping = _read_centers(ws, st)
        mapping[receptor_pdbqt] = (float(center[0]), float(center[1]), float(center[2]), float(size))
        _write_centers(ws, st, mapping)

    def _clean_pdb(
        in_path: Path,
        out_path: Path,
        remove_hets: list[str],
        remove_chains: list[str],
        remove_all_hets: bool = False,
        altloc_mode: str = "collapse",
    ):
        """
        Clean PDB file:
        - Remove selected HETATMs, chains, or all HETATMs.
        - Handle altLoc (collapse=first conformer only).
        - Renumber atoms sequentially (required for valid CONECT).
        - Drop or fix CONECT records to only reference surviving atoms.
        """
        serial_map = {}
        seen_altlocs = {}
        new_lines = []
        new_serial = 1

        with open(in_path) as fin:
            for line in fin:
                rec = line[:6].strip().upper()

                if rec in ("ATOM", "HETATM"):
                    resname = line[17:20].strip().upper()
                    chain   = line[21].strip().upper()
                    altloc  = line[16].strip()
                    old_serial = int(line[6:11])

                    if remove_all_hets and rec == "HETATM":
                        continue
                    if resname in remove_hets:
                        continue
                    if chain in remove_chains:
                        continue

                    if altloc and altloc_mode == "collapse":
                        key = (line[12:16].strip(), resname, chain, line[22:26].strip(), line[26].strip())
                        if key in seen_altlocs:
                            continue
                        seen_altlocs[key] = True

                    serial_map[old_serial] = new_serial
                    line = line[:6] + f"{new_serial:5d}" + line[11:]
                    new_lines.append(line)
                    new_serial += 1

                elif rec == "CONECT":
                    continue
                else:
                    new_lines.append(line)

        # rebuild CONECT
        with open(in_path) as fin:
            for line in fin:
                if not line.startswith("CONECT"):
                    continue
                refs = [line[i:i+5] for i in range(6, len(line), 5) if line[i:i+5].strip()]
                refs = [int(r) for r in refs if r.strip()]
                new_refs = [serial_map[r] for r in refs if r in serial_map]
                if not new_refs:
                    continue
                base_old = int(line[6:11])
                if base_old not in serial_map:
                    continue
                base_new = serial_map[base_old]
                new_line = f"CONECT{base_new:5d}" + "".join(f"{r:5d}" for r in new_refs) + "\n"
                new_lines.append(new_line)

        with open(out_path, "w") as fout:
            fout.writelines(new_lines)

    def _resolve_receptor_preparer(prefer: str = "auto") -> Tuple[Optional[str], Optional[List[str]], Optional[Dict[str, str]]]:
        """Resolve only a receptor-aware PDBQT preparer; never substitute Open Babel."""
        prefer = (prefer or "auto").strip().lower()

        def meeko():
            executable = shutil.which("mk_prepare_receptor.py")
            return ("meeko", [executable], None) if executable else (None, None, None)

        def adt_module():
            try:
                installed = importlib.util.find_spec("AutoDockTools.Utilities24.prepare_receptor4") is not None
            except ModuleNotFoundError:
                installed = False
            if installed:
                return ("adt_module", [sys.executable, "-m", "AutoDockTools.Utilities24.prepare_receptor4"], None)
            return None, None, None

        def adt_local():
            script = APP_ROOT / "AutoDockTools_py3" / "AutoDockTools" / "Utilities24" / "prepare_receptor4.py"
            if not script.exists():
                return None, None, None
            env = os.environ.copy()
            adt_root = str(APP_ROOT / "AutoDockTools_py3")
            env["PYTHONPATH"] = adt_root + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
            return "adt_local", [sys.executable, str(script)], env

        def mgl():
            executable = shutil.which("prepare_receptor4.py")
            return ("mgltools", [executable], None) if executable else (None, None, None)

        choices = {
            "auto": (meeko, adt_module, adt_local, mgl),
            "meeko": (meeko,),
            "adt": (adt_module, adt_local),
            "mgl": (mgl,),
        }
        if prefer not in choices:
            return None, None, None
        for candidate in choices[prefer]:
            kind, command, env = candidate()
            if kind:
                return kind, command, env
        return None, None, None

    def _inspect_receptor_pdbqt(path: Path) -> Dict[str, Any]:
        """Reject the known Open-Babel-style empty-charge/typing failure mode."""
        atoms = []
        for raw in path.read_text(errors="replace").splitlines():
            if not raw.startswith(("ATOM", "HETATM")):
                continue
            fields = raw.split()
            if len(fields) < 2:
                continue
            atom_name = raw[12:16].strip() or fields[2]
            try:
                charge = float(raw[70:76].strip())
            except ValueError:
                try:
                    charge = float(fields[-2])
                except (IndexError, ValueError):
                    charge = 0.0
            atom_type = raw[77:].strip().split()[0] if raw[77:].strip() else (fields[-1] if fields else "")
            atoms.append((atom_name, charge, atom_type))

        errors: List[str] = []
        warnings: List[str] = []
        if not atoms:
            errors.append("PDBQT contains no ATOM/HETATM records.")
        if atoms and all(abs(charge) < 1e-6 for _, charge, _ in atoms):
            errors.append("All PDBQT partial charges are zero.")

        nitrogens = [(name, atom_type) for name, _, atom_type in atoms if name.upper().startswith("N")]
        na_nitrogen_count = sum(atom_type.upper() == "NA" for _, atom_type in nitrogens)
        if len(nitrogens) >= 10 and na_nitrogen_count == 0:
            errors.append("No nitrogen atoms were typed NA, which is not chemically credible for a protein receptor.")
        if len(nitrogens) >= 10 and na_nitrogen_count / len(nitrogens) >= 0.95:
            errors.append("Nearly all nitrogen atoms were typed NA, which is not chemically credible for a protein receptor.")

        polar_atoms = [atom_type.upper() for _, _, atom_type in atoms if atom_type.upper() in {"N", "NA", "OA", "SA"}]
        hydrogens = [atom_type.upper() for _, _, atom_type in atoms if atom_type.upper() in {"HD", "HS"}]
        if len(polar_atoms) >= 10 and not hydrogens:
            errors.append("No polar hydrogens were written despite a protein-sized set of polar atoms.")

        return {
            "atom_count": len(atoms),
            "polar_hydrogen_count": len(hydrogens),
            "nonzero_charge_count": sum(abs(charge) >= 1e-6 for _, charge, _ in atoms),
            "nitrogen_count": len(nitrogens),
            "na_nitrogen_count": na_nitrogen_count,
            "warnings": warnings,
            "errors": errors,
        }

    def _preparation_candidates(backend: str, fallback: str) -> List[Tuple[str, List[str], Optional[Dict[str, str]]]]:
        """Return explicitly authorized preparer candidates, in execution order."""
        kind, command, env = _resolve_receptor_preparer(backend)
        if not kind or not command:
            return []
        candidates = [(kind, command, env)]
        fallback = (fallback or "none").strip().lower()
        if fallback == "alternate":
            for alternate_backend in ("meeko", "adt", "mgl"):
                alt_kind, alt_command, alt_env = _resolve_receptor_preparer(alternate_backend)
                if alt_kind and alt_command and alt_kind not in {item[0] for item in candidates}:
                    candidates.append((alt_kind, alt_command, alt_env))
        elif fallback == "openbabel":
            executable = shutil.which("obabel")
            if executable:
                candidates.append(("openbabel", [executable], None))
        elif fallback == "repair_meeko":
            if not os.environ.get("DYNO"):
                meeko_kind, meeko_command, meeko_env = _resolve_receptor_preparer("meeko")
                if meeko_kind and meeko_command:
                    candidates.append(("meeko_repaired", meeko_command, meeko_env))
            executable = shutil.which("obabel")
            if executable:
                # The final compatibility step is deliberately explicit in the
                # UI/API fallback setting and is recorded in the response. On
                # Heroku it also avoids PDBFixer's large-structure memory use.
                candidates.append(("openbabel", [executable], None))
        return candidates

    def _repair_receptor_for_meeko(cleaned_path: Path, repaired_path: Path, ph: float, logf) -> Dict[str, Any]:
        """Repair missing atoms, protonate, and relax a receptor before a Meeko retry."""
        try:
            from pdbfixer import PDBFixer
            from openmm import LangevinMiddleIntegrator, LocalEnergyMinimizer, unit
            from openmm.app import ForceField, NoCutoff, PDBFile, Simulation
        except ImportError as exc:
            raise CenterResolutionError(
                "receptor_repair_unavailable",
                "The repair fallback requires PDBFixer and OpenMM, which are not installed.",
                {"exception": str(exc)},
                500,
            ) from exc

        logf.write(f"Repair fallback: rebuilding missing heavy atoms and adding hydrogens at pH {ph:.2f}.\n")
        fixer = PDBFixer(filename=str(cleaned_path))
        fixer.findMissingResidues()
        skipped_missing_residue_stretches = len(fixer.missingResidues)
        # Do not model unresolved loops or termini: only repair atoms within existing residues.
        fixer.missingResidues = {}
        fixer.findNonstandardResidues()
        fixer.replaceNonstandardResidues()
        fixer.findMissingAtoms()
        missing_atom_count = sum(len(atoms) for atoms in fixer.missingAtoms.values())
        fixer.addMissingAtoms()
        fixer.addMissingHydrogens(ph)

        if os.environ.get("DYNO"):
            # An AMBER system for a large receptor exceeds the memory budget of
            # Heroku's web dyno.  Keep the repair bounded there; Meeko is still
            # tried, and the explicitly requested Open Babel compatibility
            # fallback can then take over if necessary.
            positions = fixer.positions
            logf.write("Repair fallback: skipped AMBER relaxation on Heroku's memory-constrained web dyno.\n")
        else:
            forcefield = ForceField("amber14-all.xml")
            system = forcefield.createSystem(fixer.topology, nonbondedMethod=NoCutoff, constraints=None)
            integrator = LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, 0.002 * unit.picoseconds)
            simulation = Simulation(fixer.topology, system, integrator)
            simulation.context.setPositions(fixer.positions)
            LocalEnergyMinimizer.minimize(simulation.context, maxIterations=100)
            positions = simulation.context.getState(getPositions=True).getPositions()
        with repaired_path.open("w") as handle:
            PDBFile.writeFile(fixer.topology, positions, handle, keepIds=True)
        logf.write(
            f"Repair fallback complete: rebuilt {missing_atom_count} missing heavy atoms; "
            f"left {skipped_missing_residue_stretches} missing-residue stretches unmodeled; "
            f"wrote {repaired_path.name}.\n"
        )
        return {
            "pH": ph,
            "missing_atoms_rebuilt": missing_atom_count,
            "missing_residue_stretches_unmodeled": skipped_missing_residue_stretches,
            "repaired_pdb": str(repaired_path),
        }

    def _prepare_receptor_pdbqt(cleaned_path: Path, out_path: Path, backend: str, fallback: str,
                                repair_ph: Any, logf) -> Dict[str, Any]:
        """Prepare and validate one receptor, trying only explicitly enabled fallbacks."""
        candidates = _preparation_candidates(backend, fallback)
        if not candidates:
            raise CenterResolutionError(
                "receptor_backend_unavailable",
                f"Requested receptor-preparation backend '{backend}' is unavailable. Install Meeko or select an installed ADT/MGLTools backend.",
                {"backend": backend},
                500,
            )
        attempts: List[Dict[str, Any]] = []
        repair_summary: Optional[Dict[str, Any]] = None
        try:
            ph = float(repair_ph)
        except (TypeError, ValueError) as exc:
            raise CenterResolutionError("invalid_repair_ph", "Repair pH must be a number between 0 and 14.", status_code=400) from exc
        if not 0.0 <= ph <= 14.0:
            raise CenterResolutionError("invalid_repair_ph", "Repair pH must be between 0 and 14.", status_code=400)
        for kind, base_command, backend_env in candidates:
            if kind == "meeko":
                command = [*base_command, "--read_pdb", str(cleaned_path), "--write_pdbqt", str(out_path)]
            elif kind == "meeko_repaired":
                repaired_path = cleaned_path.with_name(f"{cleaned_path.stem}_repaired.pdb")
                try:
                    repair_summary = _repair_receptor_for_meeko(cleaned_path, repaired_path, ph, logf)
                except CenterResolutionError as exc:
                    attempts.append({"backend": kind, "error": exc.message, "details": exc.details})
                    logf.write(f"[WARN] Repair fallback failed: {exc.message}\n")
                    continue
                except Exception as exc:
                    # Repair libraries may reject an unusual topology.  Turn that
                    # into a normal, traceable preparation failure rather than an
                    # uncaught HTML 500 response from the web endpoint.
                    attempts.append({"backend": kind, "error": str(exc)})
                    logf.write(f"[WARN] Repair fallback failed unexpectedly: {exc}\n")
                    continue
                command = [*base_command, "--read_pdb", str(repaired_path), "--write_pdbqt", str(out_path)]
            elif kind == "openbabel":
                command = [
                    *base_command, str(cleaned_path), "-O", str(out_path), "-xr",
                    "-p", f"{ph:.2f}", "--partialcharge", "gasteiger",
                ]
            else:
                command = [*base_command, "-r", str(cleaned_path), "-o", str(out_path), "-A", "checkhydrogens"]
            logf.write(f"Using receptor backend: {kind}\n")
            logf.write(f"Running: {' '.join(command)}\n")
            try:
                result = subprocess.run(command, stdout=logf, stderr=subprocess.STDOUT, env=backend_env)
            except OSError as exc:
                attempts.append({"backend": kind, "error": str(exc)})
                logf.write(f"[WARN] {kind} could not start: {exc}\n")
                continue
            if result.returncode != 0 or not out_path.exists():
                attempts.append({"backend": kind, "returncode": result.returncode})
                out_path.unlink(missing_ok=True)
                logf.write(f"[WARN] {kind} did not produce a usable PDBQT.\n")
                continue
            quality = _inspect_receptor_pdbqt(out_path)
            logf.write(f"PDBQT quality control: {json.dumps(quality, sort_keys=True)}\n")
            if not quality["errors"]:
                return {"backend": kind, "quality": quality, "attempts": attempts, "repair": repair_summary}
            attempts.append({"backend": kind, "quality": quality})
            out_path.unlink(missing_ok=True)
            logf.write(f"[WARN] {kind} output failed chemical-quality checks.\n")

        raise CenterResolutionError(
            "invalid_receptor_pdbqt",
            "No selected receptor-preparation backend produced a chemically valid PDBQT.",
            {"backend": backend, "fallback": fallback, "attempts": attempts},
            500,
        )

    def _build_local_repair_pack(ws: Path, receptor_rel: str, payload: Dict[str, Any]) -> Path:
        """Create a self-contained download for memory-intensive local repair."""
        raw_hets = payload.get("remove_het_csv") or payload.get("remove_hets") or "all"
        remove_all_hets = str(raw_hets).lower() == "all"
        remove_hets = [] if remove_all_hets else [str(x).strip().upper() for x in (raw_hets if isinstance(raw_hets, list) else str(raw_hets).split(",")) if str(x).strip()]
        raw_chains = payload.get("remove_chains_csv") or payload.get("remove_chains") or ""
        remove_chains = [str(x).strip().upper() for x in (raw_chains if isinstance(raw_chains, list) else str(raw_chains).split(",")) if str(x).strip()]
        altloc = payload.get("altloc", "collapse")
        source = _ensure_receptor_pdb_snapshot(ws, receptor_rel, altloc_mode=altloc)
        cleaned = ws / f"{Path(receptor_rel).stem}_local_repair_input.pdb"
        _clean_pdb(source, cleaned, remove_hets, remove_chains, remove_all_hets, altloc)
        bundle = ws / f"{Path(receptor_rel).stem}_local_repair_pack.zip"
        readme = """# Local receptor repair pack\n\nRun this on a workstation, not the public web service.\n\n```bash\nconda env create -f environment.yml\nconda activate receptor-repair\npython repair_receptor.py input_receptor.pdb --ph 7.4\n```\n\nUpload the resulting `input_receptor_repaired.pdb` back to PrepServer, reuse the same docking center, select Meeko, then build the normal docking package. The script intentionally does not model missing residue stretches.\n"""
        with zipfile.ZipFile(bundle, "w", zipfile.ZIP_DEFLATED) as archive:
            archive.write(cleaned, "input_receptor.pdb")
            archive.write(APP_ROOT / "tools" / "local_receptor_repair.py", "repair_receptor.py")
            archive.write(APP_ROOT / "tools" / "local_receptor_repair_environment.yml", "environment.yml")
            archive.writestr("README.md", readme)
        return bundle





    
    # ---------- PDB/PDBQT first-model stripper ----------
    def _write_first_model_only(src_path: Path, dst_path: Path) -> None:
        """
        Copy src_path to dst_path but keep only the first MODEL...ENDMDL block.
        If no MODEL lines exist, copy the whole file. Works for .pdb and .pdbqt.
        """
        in_model = False
        got_model = False
        buf = []
        with open(src_path, "r") as fin:
            for line in fin:
                # PDB / PDBQT are column-based but MODEL/ENDMDL are at column 1
                rec = line[:6].strip().upper()
                if rec == "MODEL" and not got_model:
                    in_model = True
                    got_model = True
                    buf.append(line)
                    continue
                if rec == "ENDMDL" and in_model:
                    buf.append(line)
                    in_model = False
                    break  # stop after first model
                if in_model:
                    buf.append(line)

        if got_model:
            # We captured a MODEL block
            dst_path.write_text("".join(buf))
        else:
            # No MODEL section; copy the whole file
            dst_path.write_text(src_path.read_text())

    
    
    
    # ---------- WORKSPACE ----------
    @app.post("/api/workspace")
    @login_required
    def api_workspace():
        stamp = time.strftime("%m-%d-%Y-%H-%M-%S")
        uname = _public_name()
        jobname = f"{stamp}-{uname}"
        ws = make_workspace(_ws(jobname))
        _save_state(ws, {"receptors": [], "centers_csv": "vina_centers.csv",
                         "ligands_uploaded": False, "ligand_info": {}, "prep_job": None})
        return jsonify({"jobname": jobname, "workspace": str(ws)})

    # ---------- RECEPTOR INGEST ----------
    @app.post("/api/receptors/upload")
    @login_required
    def api_receptors_upload():
        jobname = request.form.get("jobname", "")
        ws = _ws(jobname)
        if not ws.exists():
            return ("workspace missing", 400)
        mode = request.form.get("mode")
        f = request.files.get("file")
        if not f:
            return ("no file", 400)

        rec_dir = ensure_subdir(ws, "Receptors")
        added: List[str] = []
        if mode == "single":
            out = rec_dir / Path(f.filename).name
            out.parent.mkdir(parents=True, exist_ok=True)
            f.save(out)
            if out.suffix.lower() in {".pdb", ".pdbqt", ".cif", ".mmcif", ".ent"}:
                added.append(str(Path("Receptors") / out.name))
        elif mode == "zip":
            save_uploaded_zip(f, rec_dir)
            for p in sorted(rec_dir.rglob("*")):
                if p.suffix.lower() in {".pdb", ".pdbqt", ".cif", ".mmcif", ".ent"}:
                    added.append(str(Path("Receptors") / p.relative_to(rec_dir)))
        else:
            return ("bad mode", 400)

        st = _load_state(ws)
        have = {r["rel"] for r in st["receptors"]}
        for rel in added:
            if rel not in have and len(st["receptors"]) < current_app.config["MAX_RECEPTORS"]:
                st["receptors"].append({"rel": rel, "display": Path(rel).name, "status": "new"})
        _save_state(ws, st)
        return jsonify({"count": len(st["receptors"]), "receptors": st["receptors"]})

    @app.post("/api/receptors/fetch")
    @login_required
    def api_receptors_fetch():
        jobname = request.form.get("jobname", "")
        pdbid = (request.form.get("pdb") or "").strip()
        chains = (request.form.get("chains") or "").strip()
        if not pdbid:
            return ("missing pdb", 400)
        ws = _ws(jobname)
        if not ws.exists():
            return ("workspace missing", 400)

        rec_dir = ensure_subdir(ws, "Receptors")
        try:
            out = fetch_pdb_and_prep(pdbid, rec_dir, chains=chains)
        except ValueError as exc:
            return (str(exc), 400)
        rel = str(Path("Receptors") / Path(out["pdb_path"]).name)

        st = _load_state(ws)
        have = {r["rel"] for r in st["receptors"]}
        if rel not in have and len(st["receptors"]) < current_app.config["MAX_RECEPTORS"]:
            st["receptors"].append({"rel": rel, "display": Path(rel).name, "status": "new"})
        _save_state(ws, st)
        return jsonify({"rel": rel, "count": len(st["receptors"])})

    @app.get("/api/receptors/list")
    @login_required
    def api_receptors_list():
        jobname = request.args.get("jobname", "")
        ws = _ws(jobname)
        if not ws.exists():
            return ("workspace missing", 400)
        return jsonify(_load_state(ws))

    # Serve a file from workspace (for NGL)
    @app.get("/api/wsfile")
    @login_required
    def api_wsfile():
        jobname = request.args.get("jobname", "")
        rel = request.args.get("rel", "")
        ws = _ws(jobname)
        if not jobname or not rel or not ws.exists():
            return ("missing", 400)
        p = _resolve_workspace_file(ws, rel)
        if p is None and rel.lower().startswith("receptors/") and rel.lower().endswith(".pdb"):
            try:
                p = _ensure_receptor_pdb_snapshot(ws, rel)
            except Exception:
                p = None
        if p is None:
            return ("not found", 404)
        return send_file(p)

    @app.get("/viz/file/<jobname>/<path:rel>")
    @login_required
    def docking_visualization_file(jobname: str, rel: str):
        ws = _ws(jobname)
        if not ws.exists():
            return ("workspace missing", 404)
        p = _resolve_workspace_file(ws, rel)
        if p is None or not _path_within(ws, p) or not p.is_file():
            return ("not found", 404)
        response = send_file(p, as_attachment=False, download_name=p.name)
        response.headers["X-Content-Type-Options"] = "nosniff"
        if p.suffix.lower() in {".html", ".htm"}:
            response.headers["Content-Security-Policy"] = (
                "sandbox allow-scripts allow-forms allow-popups allow-downloads; "
                "base-uri 'none'; object-src 'none'"
            )
        return response

    @app.get("/api/wsinline")
    @login_required
    def api_wsinline():
        jobname = request.args.get("jobname", "")
        rel = request.args.get("rel", "")
        ws = _ws(jobname)
        if not ws.exists():
            return ("workspace missing", 404)
        p = _resolve_workspace_file(ws, rel)
        if p is None and rel.lower().startswith("receptors/") and rel.lower().endswith(".pdb"):
            try:
                p = _ensure_receptor_pdb_snapshot(ws, rel)
            except Exception:
                p = None
        if p is None or not _path_within(ws, p):
            return ("not found", 404)
        return send_file(p, as_attachment=False, download_name=p.name)

    # ---------- HET COUNTS ----------
    @app.get("/api/het_counts")
    @login_required
    def api_het_counts():
        jobname = request.args.get("jobname","")
        ws = _ws(jobname)
        if not ws.exists():
            return ("workspace missing", 400)
        st = _load_state(ws)

        std = {"ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE",
               "LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL",
               "SEC","PYL","MSE"}
        counts: Dict[str,int] = {}
        for rec in st.get("receptors", []):
            rel = rec.get("rel","")
            p = (ws / rel).resolve()
            if not p.exists() or not p.is_file():
                continue
            with open(p) as f:
                for line in f:
                    if line.startswith(("ATOM","HETATM")):
                        rn = line[17:20].strip().upper()
                        if rn not in std and line.startswith("HETATM"):
                            counts[rn] = counts.get(rn, 0) + 1
        return jsonify({"het_counts": counts})

    # ---------- CENTER ----------
    @app.post("/api/receptor/center")
    @login_required
    def api_receptor_center():
        data = request.get_json(force=True)
        jobname = data.get("jobname")
        rel = data.get("rel")
        size = float(data.get("size") or 20.0)
        method = (data.get("method") or "").lower()
        ws = _ws(jobname)
        src = _resolve_workspace_file(ws, rel or "")
        if src is None:
            return ("not found", 404)

        center: Optional[Tuple[float, float, float]] = None

        def _avg(pts: List[Tuple[float, float, float]]):
            n = max(1, len(pts))
            return (sum(p[0] for p in pts) / n,
                    sum(p[1] for p in pts) / n,
                    sum(p[2] for p in pts) / n)

        if method == "xyz":
            arr = data.get("center") or []
            if len(arr) == 3:
                center = (float(arr[0]), float(arr[1]), float(arr[2]))

        elif method == "selection_atoms":
            pts = [(float(x), float(y), float(z)) for x, y, z in (data.get("atoms") or [])]
            if pts:
                center = _avg(pts)

        else:
            payload = {"method": method, "size": size}
            if method == "ligand":
                payload["ligand"] = data.get("lig_resname")
                payload["chain"] = data.get("chain")
                payload["resi"] = data.get("resi")
            elif method == "residue":
                payload["resname"] = data.get("resname")
                payload["chain"] = data.get("chain")
                payload["resi"] = data.get("resi")
            try:
                result = resolve_center_from_file(src, payload)
                center = tuple(result["center"])
            except CenterResolutionError as exc:
                return (exc.message, exc.status_code)

        if center is None:
            return ("could not compute center", 400)

        pdbqt_name = Path(rel).name
        pdbqt_name = (pdbqt_name.replace(".pdb", ".pdbqt")
                                  .replace(".cif", ".pdbqt")
                                  .replace(".mmcif", ".pdbqt")
                                  .replace(".ent", ".pdbqt"))
        st = _load_state(ws)
        _upsert_center_row(ws, st, pdbqt_name, center, size)

        # status becomes CENTERED here; only becomes PREPPED after 3a
        for r in st["receptors"]:
            if r["rel"] == rel:
                r["status"] = "centered"
        _save_state(ws, st)

        # all receptors centered?
        expected = []
        for r in st.get("receptors", []):
            nm = Path(r["rel"]).name
            nm = nm.replace(".pdb", ".pdbqt").replace(".cif", ".pdbqt").replace(".mmcif", ".pdbqt").replace(".ent", ".pdbqt")
            expected.append(nm)
        csv_map = _read_centers(ws, st)
        all_centered = (len(expected) > 0 and all(n in csv_map for n in expected))

        return jsonify({"center": center, "size": size,
                        "csv": _centers_csv_path(ws, st).name,
                        "all_centered": all_centered})

    # ---------- helpers for converted detection ----------
    def _stem(p: Path) -> str:
        # basename without suffix; "HDGF_7hg9.converted.pdbqt" -> "HDGF_7hg9.converted"
        return p.name[:-len(p.suffix)] if p.suffix else p.name

    def _expected_stem(rel_name: str) -> str:
        # "HDGF_7hg9.pdb" -> "HDGF_7hg9"
        return Path(rel_name).with_suffix("").name

    def _file_matches_receptor(receptor_rel: str, pdbqt_file: Path) -> bool:
        """
        True if pdbqt filename looks like it was generated from the receptor.
        Accepts NAME.pdbqt, NAME.converted.pdbqt, NAME.anything.pdbqt
        where NAME is the receptor base (without original extension).
        """
        base = _expected_stem(receptor_rel)
        return _stem(pdbqt_file).startswith(base)

    def _mark_prepped_from_output(ws: Path, st: Dict[str, Any], out_dir: Path):
        """Update in-memory state if corresponding PDBQT exists."""
        changed = False
        files = list(out_dir.glob("*.pdbqt"))
        for r in st.get("receptors", []):
            if r.get("status") == "prepped":
                continue
            for f in files:
                if _file_matches_receptor(Path(r["rel"]).name, f):
                    r["status"] = "prepped"
                    changed = True
                    break
        if changed:
            _save_state(ws, st)

    # ---------- SUMMARY ----------
    @app.get("/api/summary")
    @login_required
    def api_summary():
        jobname = request.args.get("jobname", "")
        ws = _ws(jobname)
        if not ws.exists():
            return ("workspace missing", 400)
        st = _load_state(ws)

        out_dir = (ensure_subdir(ws, "Receptors").parent / "Receptors_PDBQT").resolve()
        if out_dir.exists():
            _mark_prepped_from_output(ws, st, out_dir)
            st = _load_state(ws)  # re-read after potential update

        total = len(st.get("receptors", []))
        centered = sum(1 for r in st.get("receptors", []) if r.get("status") in ("centered","prepped"))
        prepped  = sum(1 for r in st.get("receptors", []) if r.get("status") == "prepped")
        csv_map = _read_centers(ws, st)
        csv_rows = len(csv_map)

        expected = []
        for r in st.get("receptors", []):
            nm = Path(r["rel"]).name
            nm = nm.replace(".pdb", ".pdbqt").replace(".cif", ".pdbqt").replace(".mmcif", ".pdbqt").replace(".ent", ".pdbqt")
            expected.append(nm)

        converted = [p.name for p in sorted(out_dir.glob("*.pdbqt"))] if out_dir.exists() else []
        centers = [
            {"receptor_pdbqt": key, "center": [x, y, z], "size": size}
            for key, (x, y, z, size) in sorted(csv_map.items())
        ]

        all_receptors_centered = (total > 0 and centered == total)
        have_rows_for_all = all(n in csv_map for n in expected) if expected else False

        return jsonify({
            "jobname": jobname,
            "receptors_total": total,
            "receptors_centered": centered,
            "receptors_prepped": prepped,
            "ligands_uploaded": bool(st.get("ligands_uploaded")),
            "ligand_info": st.get("ligand_info") or {},
            "centers_csv": str(_centers_csv_path(ws, st)),
            "centers_rows": csv_rows,
            "expected_pdbqt": expected,
            "have_rows_for_all": have_rows_for_all,
            "conversion_out_dir": str(out_dir),
            "converted_count": len(converted),
            "converted_list": converted,
            "all_receptors_centered": all_receptors_centered,
            "centers": centers,
        })

    # ---------- 3a CONVERSION (batch) ----------


    @app.post("/api/prep/start")
    @login_required
    def api_prep_start():
        f = request.form
        jobname = f.get("jobname", "")
        ws = _ws(jobname)
        if not ws.exists():
            return ("workspace missing", 400)

        rec_dir = ensure_subdir(ws, "Receptors")
        st = _load_state(ws)
        recs = st.get("receptors", [])

        if not recs:
            return ("Add receptors first.", 400)

        csv_map = _read_centers(ws, st)
        expected = [Path(r["rel"]).name for r in recs]
        expected = [
            n.replace(".pdb", ".pdbqt")
             .replace(".cif", ".pdbqt")
             .replace(".mmcif", ".pdbqt")
             .replace(".ent", ".pdbqt")
            for n in expected
        ]

        if not all(n in csv_map for n in expected):
            return ("Centers CSV missing one or more receptors. Save a center for each receptor first.", 400)

        remove_hets = []
        remove_all_hets = False

        if f.get("remove_het_csv"):
            if f.get("remove_het_csv").lower() == "all":
                remove_all_hets = True
            else:
                remove_hets = [
                    x.strip().upper()
                    for x in f.get("remove_het_csv").split(",")
                    if x.strip()
                ]

        remove_chains = [
            x.strip().upper()
            for x in f.get("remove_chains_csv", "").split(",")
            if x.strip()
        ]

        altloc_mode = f.get("altloc", "collapse")
        backend = f.get("backend", "auto")
        fallback = f.get("fallback", "none")
        repair_ph = f.get("repair_ph", "7.4")

        out_dir = (rec_dir.parent / "Receptors_PDBQT").resolve()
        log_path = (ws / "prep3a.log").resolve()
        out_dir.mkdir(exist_ok=True)
        with open(log_path, "w") as logf:
            for r in recs:
                in_path = _ensure_receptor_pdb_snapshot(ws, r["rel"], altloc_mode=altloc_mode)
                cleaned_path = ws / f"{Path(r['rel']).stem}_clean.pdb"
                out_path = out_dir / Path(r["rel"]).with_suffix(".pdbqt").name

                try:
                    _clean_pdb(
                        in_path,
                        cleaned_path,
                        remove_hets,
                        remove_chains,
                        remove_all_hets,
                        altloc_mode,
                    )
                except Exception as exc:
                    logf.write(f"[ERROR] Failed to clean {in_path}: {exc}\n")
                    st["prep_job"] = {
                        "pid": None,
                        "log": str(log_path),
                        "out_dir": str(out_dir),
                    }
                    _save_state(ws, st)
                    return jsonify({
                        "ok": False,
                        "error": "receptor_cleaning_failed",
                        "message": f"Failed to clean receptor {Path(r['rel']).name}.",
                        "details": {
                            "receptor": r.get("rel"),
                            "input": str(in_path),
                            "log": str(log_path),
                            "exception": str(exc),
                        },
                    }), 500

                try:
                    _prepare_receptor_pdbqt(cleaned_path, out_path, backend, fallback, repair_ph, logf)
                except CenterResolutionError as exc:
                    logf.write(f"[ERROR] {exc.message}\n")
                    st["prep_job"] = {
                        "pid": None,
                        "log": str(log_path),
                        "out_dir": str(out_dir),
                    }
                    _save_state(ws, st)
                    return jsonify({
                        "ok": False,
                        "error": exc.error,
                        "message": exc.message,
                        "details": {**exc.details, "log": str(log_path)},
                    }), 500

        st["prep_job"] = {
            "pid": None,
            "log": str(log_path),
            "out_dir": str(out_dir),
        }
        _save_state(ws, st)

        return jsonify({
            "done": True,
            "out_dir": str(out_dir),
            "log": str(log_path),
        })

    
    # ---------- 3a CONVERSION (single) ----------
    @app.post("/api/prep/start_one")
    @login_required
    def api_prep_start_one():
        f = request.form
        jobname = f.get("jobname", "")
        rel = f.get("rel", "")
        ws = _ws(jobname)

        if not ws.exists() or not rel:
            return ("workspace or rel missing", 400)

        rec_dir = ensure_subdir(ws, "Receptors")
        st = _load_state(ws)

        csv_map = _read_centers(ws, st)
        name = Path(rel).name
        expected = (
            name.replace(".pdb", ".pdbqt")
                .replace(".cif", ".pdbqt")
                .replace(".mmcif", ".pdbqt")
                .replace(".ent", ".pdbqt")
        )

        if expected not in csv_map:
            return ("Save a center for this receptor first.", 400)

        remove_hets = []
        remove_all_hets = False

        if f.get("remove_het_csv"):
            if f.get("remove_het_csv").lower() == "all":
                remove_all_hets = True
            else:
                remove_hets = [
                    x.strip().upper()
                    for x in f.get("remove_het_csv").split(",")
                    if x.strip()
                ]

        remove_chains = [
            x.strip().upper()
            for x in f.get("remove_chains_csv", "").split(",")
            if x.strip()
        ]

        altloc_mode = f.get("altloc", "collapse")
        backend = f.get("backend", "auto")
        fallback = f.get("fallback", "none")
        repair_ph = f.get("repair_ph", "7.4")

        out_dir = (rec_dir.parent / "Receptors_PDBQT").resolve()
        log_path = (ws / "prep3a.log").resolve()
        out_dir.mkdir(exist_ok=True)

        in_path = _ensure_receptor_pdb_snapshot(ws, rel, altloc_mode=altloc_mode)
        cleaned_path = ws / f"{Path(name).stem}_clean.pdb"
        out_path = out_dir / Path(name).with_suffix(".pdbqt").name

        try:
            _clean_pdb(
                in_path,
                cleaned_path,
                remove_hets,
                remove_chains,
                remove_all_hets,
                altloc_mode,
            )
        except Exception as exc:
            with open(log_path, "a") as logf:
                logf.write(f"[ERROR] Failed to clean {in_path}: {exc}\n")

            st["prep_job"] = {
                "pid": None,
                "log": str(log_path),
                "out_dir": str(out_dir),
            }
            _save_state(ws, st)

            return jsonify({
                "ok": False,
                "error": "receptor_cleaning_failed",
                "message": f"Failed to clean receptor {name}.",
                "details": {
                    "receptor": rel,
                    "input": str(in_path),
                    "log": str(log_path),
                    "exception": str(exc),
                },
            }), 500

        with open(log_path, "a") as logf:
            try:
                _prepare_receptor_pdbqt(cleaned_path, out_path, backend, fallback, repair_ph, logf)
            except CenterResolutionError as exc:
                logf.write(f"[ERROR] {exc.message}\n")
                st["prep_job"] = {"pid": None, "log": str(log_path), "out_dir": str(out_dir)}
                _save_state(ws, st)
                return jsonify({
                    "ok": False,
                    "error": exc.error,
                    "message": exc.message,
                    "details": {**exc.details, "log": str(log_path)},
                }), 500

        st["prep_job"] = {
            "pid": None,
            "log": str(log_path),
            "out_dir": str(out_dir),
        }
        _save_state(ws, st)

        return jsonify({
            "done": True,
            "out": str(out_path),
            "log": str(log_path),
        })



    # ---------- 3a STATUS ----------
    @app.get("/api/prep/status")
    @login_required
    def api_prep_status():
        jobname = request.args.get("jobname", "")
        ws = _ws(jobname)
        st = _load_state(ws)
        info = st.get("prep_job") or {}
        if not info:
            return jsonify({"running": False, "done": False, "log": ""})

        pid = info.get("pid")
        try:
            os.kill(pid, 0)
            running = True
        except Exception:
            running = False

        lp = Path(info.get("log", ""))
        log = lp.read_text()[-8000:] if lp.exists() else ""
        out_dir = Path(info.get("out_dir", "")).resolve()

        # Determine "done": each receptor must have at least one matching *.pdbqt
        st_now = _load_state(ws)
        receptor_names = [Path(r["rel"]).name for r in st_now.get("receptors", [])]
        files = list(out_dir.glob("*.pdbqt")) if out_dir.exists() else []
        matched = 0
        for rel in receptor_names:
            if any(_file_matches_receptor(rel, f) for f in files):
                matched += 1
        done = (matched == len(receptor_names) and matched > 0)

        # Mark prepped immediately when matching files appear
        if files:
            _mark_prepped_from_output(ws, st_now, out_dir)

        return jsonify({"running": running, "done": done, "log": log})

    # ---------- LIGANDS ----------
    @app.post("/api/ligands/upload")
    @login_required
    def api_lig_upload():
        jobname = request.form.get("jobname", "")
        mode = request.form.get("mode")
        ws = _ws(jobname)
        if not ws.exists():
            return ("workspace missing", 400)
        lig_dir = ensure_subdir(ws, "Ligands")
        result: Dict[str, Any]

        if mode == "single":
            f = request.files.get("file")
            if not f:
                return ("no file", 400)
            result = save_uploaded_ligand_folder([f], lig_dir)
            upload_name = Path(f.filename).name
        elif mode == "zip":
            f = request.files.get("file")
            if not f:
                return ("no file", 400)
            result = save_uploaded_ligand_zip(f, lig_dir)
            upload_name = Path(f.filename).name
        elif mode == "folder":
            files = request.files.getlist("files")
            if not files:
                return ("no files", 400)
            result = save_uploaded_ligand_folder(files, lig_dir)
            raw_folder = request.form.get("folder_name", "").strip()
            upload_name = raw_folder or Path((files[0].filename or "").split("/", 1)[0]).name or "Ligands"
        else:
            return ("bad mode", 400)

        if not result["accepted_count"]:
            return jsonify({
                "ok": False,
                "error": "No supported ligand files were found. Upload .sdf, .smiles, .smi, or .csv files.",
                **result,
            }), 400

        csv_meta = _csv_upload_metadata(lig_dir, result)
        st = _load_state(ws)
        st["ligands_uploaded"] = True
        st["ligand_info"] = {
            "upload_mode": mode,
            "filename": upload_name,
            "accepted_files": result["accepted_files"],
            "accepted_count": result["accepted_count"],
            "ignored_files": result["ignored_files"],
            "warnings": result["warnings"],
            "is_csv": result["is_csv"],
            "filetypes": result["filetypes"],
            "ligands_root": result["ligands_root"],
            **csv_meta,
        }
        _save_state(ws, st)
        return jsonify({"ok": True, **st["ligand_info"]})

    @app.post("/api/ligands/extract")
    @login_required
    def api_lig_extract():
        data = request.get_json(silent=True) or dict(request.form.items())
        jobname = (data.get("jobname") or "").strip()
        rel = (data.get("rel") or data.get("receptor") or "").strip()
        ws = _ws(jobname)
        if not ws.exists():
            return ("workspace missing", 400)
        if not rel:
            return ("missing receptor", 400)
        selection = {
            "resname": data.get("resname") or data.get("het") or data.get("ligand"),
            "chain": data.get("chain"),
            "resi": data.get("resi"),
            "insertion_code": data.get("insertion_code") or data.get("icode"),
        }
        try:
            extracted = _extract_bound_ligand_sdf(ws, rel, selection, requested_name=(data.get("filename") or ""))
        except CenterResolutionError as exc:
            return jsonify(exc.to_dict()), exc.status_code

        lig_dir = ensure_subdir(ws, "Ligands")
        info = _ligand_files_metadata(lig_dir, "extracted", extracted["target_name"], source=extracted["source"])
        st = _load_state(ws)
        st["ligands_uploaded"] = True
        st["ligand_info"] = info
        _save_state(ws, st)
        return jsonify({"ok": True, "extracted": extracted, **info})

    @app.post("/api/ligands/curated")
    @login_required
    def api_lig_curated():
        jobname = request.form.get("jobname", "")
        library_key = request.form.get("library", "")
        ws = _ws(jobname)
        if not ws.exists():
            return ("workspace missing", 400)
        curated = _curated_ligand_source(library_key)
        if not curated:
            return jsonify({"ok": False, "error": "Curated ligand library not found."}), 404

        lig_dir = ensure_subdir(ws, "Ligands")
        source_path = curated["path"]
        target_path = lig_dir / source_path.name
        shutil.copy2(source_path, target_path)

        result = {
            "accepted_files": [target_path.name],
            "accepted_count": 1,
            "ignored_files": [],
            "warnings": [],
            "is_csv": True,
            "filetypes": [".csv"],
            "ligands_root": str(lig_dir),
            "headers": curated["headers"],
            "suggested_smiles_col": curated["suggested_smiles_col"],
            "suggested_id_col": curated["suggested_id_col"],
            "curated_library": {
                "key": curated["key"],
                "label": curated["label"],
                "description": curated["description"],
            },
        }

        st = _load_state(ws)
        st["ligands_uploaded"] = True
        st["ligand_info"] = {
            "upload_mode": "curated",
            "filename": source_path.name,
            **result,
        }
        _save_state(ws, st)
        return jsonify({"ok": True, **st["ligand_info"]})

    # ---------- BUILD ----------
    @app.post("/api/campaigns/inspect")
    @login_required
    def api_campaign_inspect():
        uploaded = request.files.get("package_zip")
        if uploaded is None or not uploaded.filename or not uploaded.filename.lower().endswith(".zip"):
            return jsonify({"ok": False, "message": "Upload the AutoDock/Vina package as a .zip file."}), 400
        token = uuid.uuid4().hex
        root = Path(current_app.config["TMP_ROOT"]) / "CampaignUploads" / token / "source"
        try:
            extract_package(uploaded.stream, root)
            report = inspect_package(root)
        except (ValueError, zipfile.BadZipFile, OSError) as exc:
            shutil.rmtree(root.parent, ignore_errors=True)
            return jsonify({"ok": False, "message": str(exc)}), 400
        if not report["ligand_inputs"]:
            return jsonify({"ok": False, "message": "No raw CSV, SDF, SMI, or SMILES ligand input was found in this ZIP."}), 400
        if not report["receptors"] or not report["centers"]:
            return jsonify({"ok": False, "message": "The ZIP needs prepared receptor .pdbqt file(s) and a vina_centers.csv file."}), 400
        return jsonify({"ok": True, "token": token, **report})

    @app.post("/api/campaigns/build")
    @login_required
    def api_campaign_build():
        payload = request.get_json(silent=True) or request.form.to_dict()
        token = str(payload.get("token") or "").strip()
        if not re.fullmatch(r"[0-9a-f]{32}", token):
            return jsonify({"ok": False, "message": "The uploaded package session is invalid. Inspect the ZIP again."}), 400
        source = Path(current_app.config["TMP_ROOT"]) / "CampaignUploads" / token / "source"
        if not source.is_dir():
            return jsonify({"ok": False, "message": "The uploaded package session has expired. Inspect the ZIP again."}), 404
        try:
            selected_input = str(payload.get("ligand_input") or "")
            if selected_input.lower().endswith(".csv") and (not str(payload.get("csv_smiles_col") or "").strip() or not str(payload.get("csv_id_col") or "").strip()):
                return jsonify({"ok": False, "message": "Select both the SMILES and compound-ID columns for a CSV campaign."}), 400
            state_flags = []
            if payload.get("enumerate_protomers") in (True, "true", "1", "on"):
                state_flags = ["--enumerate-protomers"]
            for key, flag, default in (("ph_min", "--ph-min", 6.8), ("ph_max", "--ph-max", 7.4), ("ph_precision", "--ph-precision", 0.5), ("max_protomers", "--max-protomers", 4), ("max_tautomers", "--max-tautomers", 4), ("max_transforms", "--max-transforms", 200)):
                value = payload.get(key, default)
                state_flags.extend([flag, str(value)])
            settings = {
                "queue": str(payload.get("queue") or "normal").strip(),
                "project": str(payload.get("project") or "brd").strip(),
                "confgen_workers": int(payload.get("confgen_workers") or 16),
                "vina_workers": int(payload.get("vina_workers") or 8),
                "mem_per_core": int(payload.get("mem_per_core") or 8000),
                "confgen_walltime": str(payload.get("confgen_walltime") or "48:00").strip(),
                "vina_walltime": str(payload.get("vina_walltime") or "240:00").strip(),
                "confgen_poses": int(payload.get("confgen_poses") or 64),
                "vina_poses": int(payload.get("vina_poses") or 20),
                "exhaustiveness": int(payload.get("exhaustiveness") or 8),
                "min_rmsd": float(payload.get("min_rmsd") or 1.0),
                "energy_range": payload.get("energy_range") or "",
                "seed": payload.get("seed") or "",
                "retain_top_poses": int(payload.get("retain_top_poses") or 0),
                "max_parallel": int(payload.get("max_parallel") or 3),
                "csv_smiles_col": str(payload.get("csv_smiles_col") or "").strip(),
                "csv_id_col": str(payload.get("csv_id_col") or "").strip(),
                "setup": str(payload.get("setup") or "").strip(),
                "enumerate_protomers": payload.get("enumerate_protomers") in (True, "true", "1", "on"),
                "max_protomers": int(payload.get("max_protomers") or 4),
                "max_tautomers": int(payload.get("max_tautomers") or 4),
                "state_flags": state_flags,
            }
            manifest = build_campaign(
                source_root=source,
                app_root=APP_ROOT,
                output_root=source.parent / "bundles",
                campaign_name=campaign_safe_name(str(payload.get("campaign_name") or "campaign-001")),
                ligand_rel=selected_input,
                split_mode=str(payload.get("split_mode") or "group_size"),
                split_value=int(payload.get("split_value") or 500),
                batch_prefix=str(payload.get("batch_prefix") or "batch"),
                settings=settings,
            )
            bundle = Path(manifest.pop("path"))
            archive_base = source.parent / manifest["campaign"]
            archive = Path(shutil.make_archive(str(archive_base), "zip", root_dir=bundle.parent, base_dir=bundle.name))
            return jsonify({"ok": True, "manifest": manifest, "download_url": url_for("download", path=str(archive)), "submit_command": "./submit_campaign.sh"})
        except (ValueError, subprocess.CalledProcessError, OSError) as exc:
            return jsonify({"ok": False, "message": getattr(exc, "stderr", None) or str(exc)}), 400

    @app.post("/api/build")
    @login_required
    def api_build():
        f = request.form
        jobname = f.get("jobname", "")
        ws = _ws(jobname)
        if not ws.exists():
            return ("workspace missing", 400)

        package_mode = normalize_package_mode(
            f,
            default_mode=current_app.config["DEFAULT_PACKAGE_MODE"],
            lsf_enabled=current_app.config["ENABLE_LSF_PACKAGE"],
        )
        if package_mode in {"joey_lsf", "mainak_lsf", "triton_lsf", "custom_lsf"} and not current_app.config["ENABLE_LSF_PACKAGE"]:
            return ("lsf packaging is disabled", 400)

        st = _load_state(ws)
        if not st["receptors"]:
            return ("add receptors first", 400)

        # Verify centers CSV covers all expected receptors
        csv_map = _read_centers(ws, st)
        expected = [Path(r["rel"]).name for r in st["receptors"]]
        expected = [
            n.replace(".pdb", ".pdbqt")
            .replace(".cif", ".pdbqt")
            .replace(".mmcif", ".pdbqt")
            .replace(".ent", ".pdbqt")
            for n in expected
        ]
        if not all(n in csv_map for n in expected):
            return ("centers csv is incomplete", 400)

        if not st.get("ligands_uploaded"):
            return ("upload ligands first", 400)

        ligand_info = st.get("ligand_info") or {}

        # Build the job tree (copies real scripts, receptors, ligands, etc.)
        jobroot, warnings = assemble_job_tree(ws, ws / "Receptors", ws / "Ligands", package_mode=package_mode)
        lsf_dir = jobroot  # write .lsf files directly into jobroot

        # ---------- Normalize inputs from the form (no frontend changes required) ----------
        def _get_int(*keys, default):
            for k in keys:
                v = f.get(k, "").strip()
                if v:
                    try:
                        return int(v)
                    except Exception:
                        pass
            return int(default)

        def _get_str(*keys, default=""):
            for k in keys:
                v = f.get(k)
                if v is not None and v.strip() != "":
                    return v.strip()
            return default

        # ConfGen parameters
        poses_conf        = _get_int("confgen_poses", "poses_conf", "poses", default=64)
        inferred_lig_mode, inferred_lig_filetype, inferred_single_sdf = infer_ligand_workflow(ligand_info)
        lig_mode          = _get_str("lig_mode", default=inferred_lig_mode)  # "1" CSV, "2" folder, "3" single SDF
        lig_filetype      = _get_str("lig_filetype", "filetype", default=inferred_lig_filetype)
        csv_smiles_col    = _get_str("csv_smiles_col", "smiles_col", default="")
        csv_id_col        = _get_str("csv_id_col", "id_col", default="")
        single_sdf_rel    = _get_str("single_sdf_rel", "single_sdf", default=inferred_single_sdf or "")

        if lig_mode == "1" and not csv_smiles_col:
            return ("select a CSV SMILES column before building", 400)

        # Vina parameters
        poses_vina        = _get_int("vina_poses", "poses_vina", default=20)
        profile = profile_for_mode(
            package_mode,
            {
                **f,
                "lsf_email": _get_str("lsf_email", "email", default=""),
                "notify_begin": f.get("notify_begin"),
                "notify_end": f.get("notify_end"),
                "queue": _get_str("queue", default="general"),
                "project": _get_str("project", default=""),
                "workers": _get_int("workers", "ncores", default=16),
                "mem_per_core": _get_int("mem_per_core", "mem", default=2000),
                "confgen_walltime": _get_str("confgen_walltime", "walltime_confgen", default="48:00"),
                "vina_walltime": _get_str("vina_walltime", "walltime_vina", "walltime", default="96:00"),
                "conda_sh": _get_str("conda_sh", default=""),
                "conda_env": _get_str("conda_env", default=""),
                "vina_path": _get_str("vina_path", "vina_exe", default=""),
                "python_command": _get_str("python_command", default='$(command -v python3 || command -v python)'),
                "setup_commands": f.get("setup_commands") or _get_str("env_line", default=current_app.config["DEFAULT_ENV_LINE"]),
            },
        )

        if package_mode in {"joey_lsf", "mainak_lsf", "triton_lsf", "custom_lsf"}:
            build_confgen_lsfs(
                jobroot, lsf_dir, profile=profile, poses=poses_conf,
                lig_mode=lig_mode, lig_filetype=lig_filetype,
                csv_smiles_col=csv_smiles_col, csv_id_col=csv_id_col,
                single_sdf_rel=(single_sdf_rel or None)
            )

            build_vina_lsfs(
                jobroot, lsf_dir, profile=profile, poses=poses_vina
            )
            build_pymol_lsf(jobroot, lsf_dir, profile=profile)
            build_compacted_sdf_html_lsf(jobroot, lsf_dir, profile=profile)
        else:
            build_portable_runners(jobroot)

        # Optional tag-based rename (no-op unless TAG column exists)
        rename_centers_with_tags(jobroot)

        # Zip the job folder
        z = zip_job_tree(jobroot)
        return jsonify(
            {
                "zip": str(z),
                "download_url": url_for("download", path=str(z)),
                "package_mode": package_mode,
                "warnings": warnings,
            }
        )

    # ---------- VERSIONED HEADLESS API ----------
    def _v1_ok(data: Optional[Dict[str, Any]] = None, warnings: Optional[List[str]] = None, status: int = 200):
        return jsonify({"ok": True, "data": data or {}, "warnings": warnings or []}), status

    def _v1_error(error: str, message: str, status: int = 400, details: Optional[Dict[str, Any]] = None):
        return jsonify({"ok": False, "error": error, "message": message, "details": details or {}}), status

    def _json_payload() -> Dict[str, Any]:
        if request.is_json:
            return request.get_json(silent=True) or {}
        return dict(request.form.items())

    def _sanitize_workspace_name(value: str) -> str:
        value = re.sub(r"[^A-Za-z0-9._-]+", "-", (value or "").strip()).strip(".-_")
        return value[:80] or _public_name()

    def _new_jobname(requested: str = "", reuse: bool = False) -> Tuple[str, Path, bool]:
        safe = _sanitize_workspace_name(requested)
        if requested:
            candidate = safe
            ws = _ws(candidate)
            if reuse and ws.exists():
                return candidate, ws, True
            if not ws.exists():
                return candidate, make_workspace(ws), False
        stamp = time.strftime("%m-%d-%Y-%H-%M-%S")
        base = f"{stamp}-{safe}"
        candidate = base
        idx = 2
        while _ws(candidate).exists():
            candidate = f"{base}-{idx}"
            idx += 1
        return candidate, make_workspace(_ws(candidate)), False

    def _initial_state() -> Dict[str, Any]:
        return {"receptors": [], "centers_csv": "vina_centers.csv",
                "ligands_uploaded": False, "ligand_info": {}, "prep_job": None}

    def _receptor_pdbqt_name(rel: str) -> str:
        return (Path(rel).name.replace(".pdb", ".pdbqt")
                .replace(".cif", ".pdbqt")
                .replace(".mmcif", ".pdbqt")
                .replace(".ent", ".pdbqt"))

    def _resolve_receptor_for_api(ws: Path, st: Dict[str, Any], payload: Dict[str, Any]) -> Tuple[Optional[str], Optional[Path]]:
        requested = (payload.get("receptor") or payload.get("rel") or "").strip()
        receptors = st.get("receptors", [])
        rel = ""
        if requested:
            for rec in receptors:
                if requested in {rec.get("rel"), rec.get("display"), Path(rec.get("rel", "")).name}:
                    rel = rec.get("rel", "")
                    break
            rel = rel or requested
        elif len(receptors) == 1:
            rel = receptors[0].get("rel", "")
        if not rel:
            return None, None
        return rel, _resolve_workspace_file(ws, rel)

    def _register_receptors(ws: Path, st: Dict[str, Any], added: List[str]) -> Dict[str, Any]:
        have = {r["rel"] for r in st["receptors"]}
        for rel in added:
            if rel not in have and len(st["receptors"]) < current_app.config["MAX_RECEPTORS"]:
                st["receptors"].append({"rel": rel, "display": Path(rel).name, "status": "new"})
                have.add(rel)
        _save_state(ws, st)
        return {"count": len(st["receptors"]), "receptors": st["receptors"]}

    def _summary_data(jobname: str, ws: Path) -> Dict[str, Any]:
        st = _load_state(ws)
        out_dir = (ensure_subdir(ws, "Receptors").parent / "Receptors_PDBQT").resolve()
        if out_dir.exists():
            _mark_prepped_from_output(ws, st, out_dir)
            st = _load_state(ws)
        total = len(st.get("receptors", []))
        centered = sum(1 for r in st.get("receptors", []) if r.get("status") in ("centered", "prepped"))
        prepped = sum(1 for r in st.get("receptors", []) if r.get("status") == "prepped")
        csv_map = _read_centers(ws, st)
        expected = [_receptor_pdbqt_name(r["rel"]) for r in st.get("receptors", [])]
        converted = [p.name for p in sorted(out_dir.glob("*.pdbqt"))] if out_dir.exists() else []
        centers = [
            {"receptor_pdbqt": key, "center": [x, y, z], "size": size}
            for key, (x, y, z, size) in sorted(csv_map.items())
        ]
        zips = sorted(ws.glob("*.zip"), key=lambda p: p.stat().st_mtime, reverse=True)
        return {
            "jobname": jobname,
            "workspace": str(ws),
            "receptors": st.get("receptors", []),
            "receptors_total": total,
            "receptors_centered": centered,
            "receptors_prepped": prepped,
            "ligands_uploaded": bool(st.get("ligands_uploaded")),
            "ligand_info": st.get("ligand_info") or {},
            "centers_csv": str(_centers_csv_path(ws, st)),
            "centers_rows": len(csv_map),
            "expected_pdbqt": expected,
            "have_rows_for_all": all(n in csv_map for n in expected) if expected else False,
            "prep_running": False,
            "prep_done": prepped == total and total > 0,
            "package_ready": bool(zips),
            "artifacts": [
                {"name": p.name, "path": str(p), "download_url": url_for("download", path=str(p))}
                for p in zips
            ],
            "conversion_out_dir": str(out_dir),
            "converted_count": len(converted),
            "converted_list": converted,
            "centers": centers,
        }

    def _resolve_center_payload(jobname: str, payload: Dict[str, Any]) -> Tuple[Dict[str, Any], Optional[str], Optional[Path]]:
        ws = _ws(jobname)
        if not ws.exists():
            raise CenterResolutionError("workspace_missing", f"Workspace {jobname} does not exist.", status_code=404)
        st = _load_state(ws)
        method = (payload.get("method") or "xyz").strip().lower()
        rel, src = _resolve_receptor_for_api(ws, st, payload)
        if method != "xyz":
            if src is None:
                raise CenterResolutionError("receptor_not_found", "A matching receptor file was not found in the workspace.", {"receptor": payload.get("receptor")}, 404)
            result = resolve_center_from_file(src, payload)
        else:
            result = resolve_center_from_file(src, payload) if src is not None else resolve_xyz(payload)
        result["jobname"] = jobname
        if rel:
            result["receptor_rel"] = rel
        return result, rel, src

    def _hetatm_instances_payload(jobname: str, payload: Dict[str, Any]) -> Dict[str, Any]:
        ws = _ws(jobname)
        if not ws.exists():
            raise CenterResolutionError("workspace_missing", f"Workspace {jobname} does not exist.", status_code=404)
        st = _load_state(ws)
        rel, src = _resolve_receptor_for_api(ws, st, payload)
        if src is None or not rel:
            raise CenterResolutionError(
                "receptor_not_found",
                "A matching receptor file was not found in the workspace.",
                {"receptor": payload.get("receptor") or payload.get("rel")},
                404,
            )
        include_water = str(payload.get("include_water", "")).strip().lower() in {"1", "true", "yes", "on"}
        instances = list_hetatm_instances_from_file(src, include_water=include_water)
        return {
            "jobname": jobname,
            "receptor": Path(rel).name,
            "receptor_rel": rel,
            "instances": instances,
            "count": len(instances),
        }

    def _prepare_workspace_receptors_for_api(jobname: str, ws: Path, payload: Dict[str, Any]) -> Dict[str, Any]:
        st = _load_state(ws)
        recs = st.get("receptors", [])
        if not recs:
            raise CenterResolutionError("no_receptors", "Add receptors first.")
        csv_map = _read_centers(ws, st)
        expected = [_receptor_pdbqt_name(r["rel"]) for r in recs]
        if not all(n in csv_map for n in expected):
            raise CenterResolutionError(
                "centers_incomplete",
                "Save a center for each receptor first.",
                {"expected_pdbqt": expected},
            )

        remove_hets: List[str] = []
        remove_all_hets = False
        raw_hets = payload.get("remove_het_csv") or payload.get("remove_hets") or ""
        if isinstance(raw_hets, list):
            remove_hets = [str(x).strip().upper() for x in raw_hets if str(x).strip()]
        elif str(raw_hets).lower() == "all":
            remove_all_hets = True
        elif raw_hets:
            remove_hets = [x.strip().upper() for x in str(raw_hets).split(",") if x.strip()]
        raw_chains = payload.get("remove_chains_csv") or payload.get("remove_chains") or ""
        remove_chains = (
            [str(x).strip().upper() for x in raw_chains if str(x).strip()]
            if isinstance(raw_chains, list)
            else [x.strip().upper() for x in str(raw_chains).split(",") if x.strip()]
        )
        altloc_mode = payload.get("altloc", "collapse")
        backend = payload.get("backend", "auto")
        fallback = payload.get("fallback", "none")
        repair_ph = payload.get("repair_ph", "7.4")
        rec_dir = ensure_subdir(ws, "Receptors")
        out_dir = (rec_dir.parent / "Receptors_PDBQT").resolve()
        log_path = (ws / "prep3a.log").resolve()
        out_dir.mkdir(exist_ok=True)
        preparations: List[Dict[str, Any]] = []

        with open(log_path, "w") as logf:
            for r in recs:
                in_path = _ensure_receptor_pdb_snapshot(ws, r["rel"], altloc_mode=altloc_mode)
                cleaned_path = ws / f"{Path(r['rel']).stem}_clean.pdb"
                out_path = out_dir / Path(r["rel"]).with_suffix(".pdbqt").name
                _clean_pdb(in_path, cleaned_path, remove_hets, remove_chains, remove_all_hets, altloc_mode)
                try:
                    result = _prepare_receptor_pdbqt(cleaned_path, out_path, backend, fallback, repair_ph, logf)
                    preparations.append({"receptor": Path(r["rel"]).name, **result})
                except CenterResolutionError as exc:
                    st["prep_job"] = {"pid": None, "log": str(log_path), "out_dir": str(out_dir)}
                    _save_state(ws, st)
                    raise CenterResolutionError(exc.error, exc.message, {**exc.details, "log": str(log_path)}, exc.status_code) from exc

        st["prep_job"] = {
            "pid": None,
            "log": str(log_path),
            "out_dir": str(out_dir),
            "preparations": preparations,
        }
        _mark_prepped_from_output(ws, st, out_dir)
        _save_state(ws, st)
        return {
            "jobname": jobname,
            "done": True,
            "out_dir": str(out_dir),
            "log": str(log_path),
            "preparations": preparations,
        }

    def _apply_curated_ligands_for_api(ws: Path, library_key: str) -> Dict[str, Any]:
        curated = _curated_ligand_source(library_key)
        if not curated:
            raise CenterResolutionError("curated_library_missing", "Curated ligand library not found.", status_code=404)

        lig_dir = ensure_subdir(ws, "Ligands")
        source_path = curated["path"]
        target_path = lig_dir / source_path.name
        shutil.copy2(source_path, target_path)
        result = {
            "accepted_files": [target_path.name],
            "accepted_count": 1,
            "ignored_files": [],
            "warnings": [],
            "is_csv": True,
            "filetypes": [".csv"],
            "ligands_root": str(lig_dir),
            "headers": curated["headers"],
            "suggested_smiles_col": curated["suggested_smiles_col"],
            "suggested_id_col": curated["suggested_id_col"],
            "curated_library": {
                "key": curated["key"],
                "label": curated["label"],
                "description": curated["description"],
            },
        }

        st = _load_state(ws)
        st["ligands_uploaded"] = True
        st["ligand_info"] = {"upload_mode": "curated", "filename": source_path.name, **result}
        _save_state(ws, st)
        return st["ligand_info"]

    def _build_workspace_package_for_api(jobname: str, ws: Path, package_opts: Dict[str, Any]) -> Tuple[Dict[str, Any], List[str]]:
        package_mode = normalize_package_mode(
            package_opts,
            current_app.config["DEFAULT_PACKAGE_MODE"],
            current_app.config["ENABLE_LSF_PACKAGE"],
        )
        st = _load_state(ws)
        if not st.get("receptors"):
            raise CenterResolutionError("no_receptors", "Add receptors first.")
        csv_map = _read_centers(ws, st)
        expected = [_receptor_pdbqt_name(r["rel"]) for r in st["receptors"]]
        if not all(n in csv_map for n in expected):
            raise CenterResolutionError("centers_incomplete", "Centers CSV is incomplete.", {"expected_pdbqt": expected})
        if not st.get("ligands_uploaded"):
            raise CenterResolutionError("ligands_missing", "Upload ligands before building a package.")

        ligand_info = st.get("ligand_info") or {}
        jobroot, warnings = assemble_job_tree(ws, ws / "Receptors", ws / "Ligands", package_mode=package_mode)

        def _int_value(*keys, default):
            for key in keys:
                if package_opts.get(key) not in (None, ""):
                    try:
                        return int(package_opts.get(key))
                    except Exception:
                        pass
            return int(default)

        def _str_value(*keys, default=""):
            for key in keys:
                if package_opts.get(key) not in (None, ""):
                    return str(package_opts.get(key)).strip()
            return default

        poses_conf = _int_value("confgen_poses", "poses_conf", "poses", default=64)
        poses_vina = _int_value("vina_poses", "poses_vina", default=20)
        inferred_lig_mode, inferred_lig_filetype, inferred_single_sdf = infer_ligand_workflow(ligand_info)
        lig_mode = _str_value("lig_mode", default=inferred_lig_mode)
        lig_filetype = _str_value("lig_filetype", "filetype", default=inferred_lig_filetype)
        csv_smiles_col = _str_value("csv_smiles_col", "smiles_col", default="")
        csv_id_col = _str_value("csv_id_col", "id_col", default="")
        single_sdf_rel = _str_value("single_sdf_rel", "single_sdf", default=inferred_single_sdf or "")
        if lig_mode == "1" and not csv_smiles_col:
            raise CenterResolutionError("csv_smiles_column_required", "Select a CSV SMILES column before building.")

        profile = profile_for_mode(
            package_mode,
            {
                **package_opts,
                "lsf_email": _str_value("lsf_email", "email", default=""),
                "notify_begin": package_opts.get("notify_begin"),
                "notify_end": package_opts.get("notify_end"),
                "queue": _str_value("queue", default="general"),
                "project": _str_value("project", default=""),
                "workers": _int_value("workers", "ncores", default=16),
                "mem_per_core": _int_value("mem_per_core", "mem", default=2000),
                "confgen_walltime": _str_value("confgen_walltime", "walltime_confgen", default="48:00"),
                "vina_walltime": _str_value("vina_walltime", "walltime_vina", "walltime", default="96:00"),
                "conda_sh": _str_value("conda_sh", default=""),
                "conda_env": _str_value("conda_env", default=""),
                "vina_path": _str_value("vina_path", "vina_exe", default=""),
                "python_command": _str_value("python_command", default="$(command -v python3 || command -v python)"),
                "setup_commands": package_opts.get("setup_commands") or _str_value("env_line", default=current_app.config["DEFAULT_ENV_LINE"]),
            },
        )
        if package_mode in {"joey_lsf", "mainak_lsf", "triton_lsf", "custom_lsf"}:
            build_confgen_lsfs(
                jobroot, jobroot, profile=profile, poses=poses_conf,
                lig_mode=lig_mode,
                lig_filetype=lig_filetype,
                csv_smiles_col=csv_smiles_col,
                csv_id_col=csv_id_col,
                single_sdf_rel=(single_sdf_rel or None),
            )
            build_vina_lsfs(jobroot, jobroot, profile=profile, poses=poses_vina)
            build_pymol_lsf(jobroot, jobroot, profile=profile)
            build_compacted_sdf_html_lsf(jobroot, jobroot, profile=profile)
        else:
            build_portable_runners(jobroot)
        rename_centers_with_tags(jobroot)
        z = zip_job_tree(jobroot)
        return {"zip": str(z), "download_url": url_for("download", path=str(z)), "package_mode": package_mode}, warnings

    def _headless_receptor_for_api(payload: Dict[str, Any], jobname: str, ws: Path) -> str:
        receptor_payload = payload.get("receptor") if isinstance(payload.get("receptor"), dict) else {}
        st = _load_state(ws)
        rel = (receptor_payload.get("rel") or receptor_payload.get("receptor") or payload.get("receptor_rel") or "").strip()
        if rel:
            resolved_rel, src = _resolve_receptor_for_api(ws, st, {"receptor": rel})
            if src is None or not resolved_rel:
                raise CenterResolutionError("receptor_not_found", "A matching receptor file was not found in the workspace.", {"receptor": rel}, 404)
            return resolved_rel

        pdbid = (receptor_payload.get("pdb_id") or receptor_payload.get("pdb") or payload.get("pdb_id") or payload.get("pdb") or "").strip()
        if not pdbid:
            receptors = st.get("receptors", [])
            if len(receptors) == 1:
                return receptors[0].get("rel", "")
            raise CenterResolutionError("missing_receptor", "Provide receptor.pdb_id, pdb_id, or receptor.rel.")

        chains = receptor_payload.get("chains") or payload.get("chains") or ""
        if isinstance(chains, list):
            chains = ",".join(str(c) for c in chains)
        try:
            out = fetch_pdb_and_prep(pdbid, ensure_subdir(ws, "Receptors"), chains=str(chains).strip())
        except ValueError as exc:
            raise CenterResolutionError("receptor_fetch_failed", str(exc), status_code=400) from exc
        rel = str(Path("Receptors") / Path(out["pdb_path"]).name)
        _register_receptors(ws, _load_state(ws), [rel])
        return rel

    def _selection_from_bound_ligand(payload: Dict[str, Any]) -> Dict[str, Any]:
        bound = payload.get("bound_ligand") if isinstance(payload.get("bound_ligand"), dict) else {}
        ligand = payload.get("ligand") if isinstance(payload.get("ligand"), dict) else {}
        return {
            "resname": bound.get("resname") or bound.get("het") or bound.get("ligand") or ligand.get("resname") or ligand.get("het"),
            "chain": bound.get("chain") or ligand.get("chain"),
            "resi": bound.get("resi") or ligand.get("resi"),
            "insertion_code": bound.get("insertion_code") or bound.get("icode") or ligand.get("insertion_code") or ligand.get("icode"),
            "filename": bound.get("filename") or ligand.get("filename"),
        }

    @app.get("/api/v1/health")
    @login_required
    def api_v1_health():
        return _v1_ok({
            "service": "autodock-vina-prepserver",
            "api_version": "v1",
            "public_mode": current_app.config.get("PUBLIC_MODE", True),
            "tmp_root": current_app.config["TMP_ROOT"],
        })

    @app.get("/api/v1/examples")
    @login_required
    def api_v1_examples():
        examples = []
        for slug, example in API_DEMOS.items():
            examples.append({
                "slug": slug,
                **example,
                "script_url": url_for("api_v1_example_script", slug=slug),
            })
        return _v1_ok({"examples": examples})

    @app.get("/api/v1/examples/<slug>/script")
    @login_required
    def api_v1_example_script(slug: str):
        example = API_DEMOS.get(slug)
        if example is None:
            return _v1_error("example_not_found", f"No API demo named {slug!r}.", 404)
        script_path = APP_ROOT / "docs" / "examples" / example["script"]
        if not script_path.is_file():
            return _v1_error("example_script_missing", f"Demo script is unavailable for {slug!r}.", 404)
        return send_file(script_path, mimetype="text/plain", as_attachment=False, download_name=script_path.name)

    @app.post("/api/v1/workspaces")
    @login_required
    def api_v1_workspaces_create():
        payload = _json_payload()
        jobname, ws, reused = _new_jobname(
            payload.get("workspace_name") or payload.get("jobname") or "",
            bool(payload.get("reuse")),
        )
        if not reused:
            _save_state(ws, _initial_state())
        return _v1_ok({"jobname": jobname, "workspace": str(ws), "reused": reused}, status=201 if not reused else 200)

    @app.get("/api/v1/workspaces/<jobname>")
    @login_required
    def api_v1_workspace_get(jobname: str):
        ws = _ws(jobname)
        if not ws.exists():
            return _v1_error("workspace_missing", f"Workspace {jobname} does not exist.", 404)
        return _v1_ok({"jobname": jobname, "workspace": str(ws), "state": _load_state(ws)})

    @app.get("/api/v1/workspaces/<jobname>/summary")
    @login_required
    def api_v1_workspace_summary(jobname: str):
        ws = _ws(jobname)
        if not ws.exists():
            return _v1_error("workspace_missing", f"Workspace {jobname} does not exist.", 404)
        return _v1_ok(_summary_data(jobname, ws))

    @app.post("/api/v1/workspaces/<jobname>/receptors/upload")
    @login_required
    def api_v1_receptors_upload(jobname: str):
        ws = _ws(jobname)
        if not ws.exists():
            return _v1_error("workspace_missing", f"Workspace {jobname} does not exist.", 404)
        mode = request.form.get("mode") or "single"
        rec_dir = ensure_subdir(ws, "Receptors")
        added: List[str] = []
        if mode == "folder":
            files = request.files.getlist("files")
            if not files:
                return _v1_error("missing_file", "No files were uploaded.", 400)
            for file_storage in files:
                out = rec_dir / Path(file_storage.filename or "").name
                file_storage.save(out)
                if out.suffix.lower() in {".pdb", ".pdbqt", ".cif", ".mmcif", ".ent"}:
                    added.append(str(Path("Receptors") / out.name))
        else:
            f = request.files.get("file")
            if not f:
                return _v1_error("missing_file", "No receptor file was uploaded.", 400)
            if mode == "zip":
                save_uploaded_zip(f, rec_dir)
                for p in sorted(rec_dir.rglob("*")):
                    if p.suffix.lower() in {".pdb", ".pdbqt", ".cif", ".mmcif", ".ent"}:
                        added.append(str(Path("Receptors") / p.relative_to(rec_dir)))
            elif mode == "single":
                out = rec_dir / Path(f.filename).name
                f.save(out)
                if out.suffix.lower() in {".pdb", ".pdbqt", ".cif", ".mmcif", ".ent"}:
                    added.append(str(Path("Receptors") / out.name))
            else:
                return _v1_error("bad_mode", "Receptor upload mode must be single, zip, or folder.", 400)
        return _v1_ok(_register_receptors(ws, _load_state(ws), added))

    @app.post("/api/v1/workspaces/<jobname>/receptors/fetch")
    @login_required
    def api_v1_receptors_fetch(jobname: str):
        payload = _json_payload()
        pdbid = (payload.get("pdb_id") or payload.get("pdb") or "").strip()
        chains = payload.get("chains") or ""
        if isinstance(chains, list):
            chains = ",".join(str(c) for c in chains)
        chains = str(chains).strip()
        if not pdbid:
            return _v1_error("missing_pdb_id", "Provide pdb_id.", 400)
        ws = _ws(jobname)
        if not ws.exists():
            return _v1_error("workspace_missing", f"Workspace {jobname} does not exist.", 404)
        try:
            out = fetch_pdb_and_prep(pdbid, ensure_subdir(ws, "Receptors"), chains=chains)
        except ValueError as exc:
            return _v1_error("receptor_fetch_failed", str(exc), 400)
        rel = str(Path("Receptors") / Path(out["pdb_path"]).name)
        data = _register_receptors(ws, _load_state(ws), [rel])
        data["rel"] = rel
        return _v1_ok(data)

    @app.get("/api/v1/workspaces/<jobname>/receptors")
    @login_required
    def api_v1_receptors_list(jobname: str):
        ws = _ws(jobname)
        if not ws.exists():
            return _v1_error("workspace_missing", f"Workspace {jobname} does not exist.", 404)
        return _v1_ok({"receptors": _load_state(ws).get("receptors", [])})

    @app.get("/api/v1/workspaces/<jobname>/hetatms")
    @login_required
    def api_v1_hetatms_list(jobname: str):
        try:
            payload = dict(request.args.items())
            return _v1_ok(_hetatm_instances_payload(jobname, payload))
        except CenterResolutionError as exc:
            return _v1_error(exc.error, exc.message, exc.status_code, exc.details)

    @app.post("/api/v1/workspaces/<jobname>/centers/resolve")
    @login_required
    def api_v1_centers_resolve(jobname: str):
        try:
            result, _rel, _src = _resolve_center_payload(jobname, _json_payload())
            return _v1_ok(result)
        except CenterResolutionError as exc:
            return _v1_error(exc.error, exc.message, exc.status_code, exc.details)

    @app.post("/api/v1/workspaces/<jobname>/centers/save")
    @login_required
    def api_v1_centers_save(jobname: str):
        ws = _ws(jobname)
        try:
            payload = _json_payload()
            result, rel, _src = _resolve_center_payload(jobname, payload)
            st = _load_state(ws)
            if not rel:
                rel, _src = _resolve_receptor_for_api(ws, st, payload)
            if not rel:
                return _v1_error("receptor_required", "Saving a center requires receptor when the workspace has zero or multiple receptors.", 400)
            _upsert_center_row(ws, st, _receptor_pdbqt_name(rel), tuple(result["center"]), result["size"])
            for receptor in st.get("receptors", []):
                if receptor.get("rel") == rel:
                    receptor["status"] = "centered"
            _save_state(ws, st)
            result["csv"] = _centers_csv_path(ws, st).name
            return _v1_ok(result)
        except CenterResolutionError as exc:
            return _v1_error(exc.error, exc.message, exc.status_code, exc.details)

    @app.get("/api/v1/workspaces/<jobname>/centers")
    @login_required
    def api_v1_centers_list(jobname: str):
        ws = _ws(jobname)
        if not ws.exists():
            return _v1_error("workspace_missing", f"Workspace {jobname} does not exist.", 404)
        st = _load_state(ws)
        centers = [
            {"receptor_pdbqt": key, "center": [x, y, z], "size": size}
            for key, (x, y, z, size) in _read_centers(ws, st).items()
        ]
        return _v1_ok({"centers": centers, "csv": str(_centers_csv_path(ws, st))})

    @app.post("/api/v1/workspaces/<jobname>/prep/start")
    @login_required
    def api_v1_prep_start(jobname: str):
        payload = _json_payload()
        ws = _ws(jobname)
        if not ws.exists():
            return _v1_error("workspace_missing", f"Workspace {jobname} does not exist.", 404)
        try:
            return _v1_ok(_prepare_workspace_receptors_for_api(jobname, ws, payload))
        except CenterResolutionError as exc:
            return _v1_error(exc.error, exc.message, exc.status_code, exc.details)

    @app.post("/api/v1/workspaces/<jobname>/prep/local-repair-pack")
    @login_required
    def api_v1_local_repair_pack(jobname: str):
        ws = _ws(jobname)
        if not ws.exists():
            return _v1_error("workspace_missing", f"Workspace {jobname} does not exist.", 404)
        payload = _json_payload()
        st = _load_state(ws)
        rel, source = _resolve_receptor_for_api(ws, st, payload)
        if not rel or source is None:
            return _v1_error("receptor_not_found", "Select one uploaded receptor for the local repair pack.", 404)
        try:
            bundle = _build_local_repair_pack(ws, rel, payload)
        except Exception as exc:
            return _v1_error("local_repair_pack_failed", "Could not create the local repair pack.", 500, {"exception": str(exc)})
        return _v1_ok({
            "receptor": Path(rel).name,
            "artifact": bundle.name,
            "download_url": url_for("api_v1_download", jobname=jobname, path=bundle.name),
        })

    @app.get("/api/v1/workspaces/<jobname>/prep/status")
    @login_required
    def api_v1_prep_status(jobname: str):
        ws = _ws(jobname)
        if not ws.exists():
            return _v1_error("workspace_missing", f"Workspace {jobname} does not exist.", 404)
        st = _load_state(ws)
        info = st.get("prep_job") or {}
        if not info:
            return _v1_ok({"jobname": jobname, "running": False, "done": False, "log": ""})
        lp = Path(info.get("log", ""))
        log = lp.read_text(errors="replace")[-8000:] if lp.exists() else ""
        out_dir = Path(info.get("out_dir", "")).resolve()
        files = list(out_dir.glob("*.pdbqt")) if out_dir.exists() else []
        receptor_names = [Path(r["rel"]).name for r in st.get("receptors", [])]
        matched = sum(1 for rel in receptor_names if any(_file_matches_receptor(rel, f) for f in files))
        done = matched == len(receptor_names) and matched > 0
        if files:
            _mark_prepped_from_output(ws, st, out_dir)
        return _v1_ok({"jobname": jobname, "running": False, "done": done, "matched_receptors": matched, "log": log})

    @app.post("/api/v1/workspaces/<jobname>/ligands/upload")
    @login_required
    def api_v1_ligands_upload(jobname: str):
        ws = _ws(jobname)
        if not ws.exists():
            return _v1_error("workspace_missing", f"Workspace {jobname} does not exist.", 404)
        mode = request.form.get("mode") or "single"
        lig_dir = ensure_subdir(ws, "Ligands")
        if mode == "single":
            f = request.files.get("file")
            if not f:
                return _v1_error("missing_file", "No ligand file was uploaded.", 400)
            result = save_uploaded_ligand_folder([f], lig_dir)
            upload_name = Path(f.filename).name
        elif mode == "zip":
            f = request.files.get("file")
            if not f:
                return _v1_error("missing_file", "No ligand ZIP was uploaded.", 400)
            result = save_uploaded_ligand_zip(f, lig_dir)
            upload_name = Path(f.filename).name
        elif mode == "folder":
            files = request.files.getlist("files")
            if not files:
                return _v1_error("missing_file", "No ligand files were uploaded.", 400)
            result = save_uploaded_ligand_folder(files, lig_dir)
            upload_name = request.form.get("folder_name", "").strip() or "Ligands"
        else:
            return _v1_error("bad_mode", "Ligand upload mode must be single, zip, or folder.", 400)
        if not result["accepted_count"]:
            return _v1_error("no_supported_ligands", "No supported ligand files were found. Upload .sdf, .smiles, .smi, or .csv files.", 400, result)
        csv_meta = _csv_upload_metadata(lig_dir, result)
        st = _load_state(ws)
        st["ligands_uploaded"] = True
        st["ligand_info"] = {"upload_mode": mode, "filename": upload_name, **result, **csv_meta}
        _save_state(ws, st)
        return _v1_ok(st["ligand_info"], warnings=result.get("warnings", []))

    @app.post("/api/v1/workspaces/<jobname>/ligands/curated")
    @login_required
    def api_v1_ligands_curated(jobname: str):
        ws = _ws(jobname)
        if not ws.exists():
            return _v1_error("workspace_missing", f"Workspace {jobname} does not exist.", 404)
        library_key = request.form.get("library", "")
        curated = _curated_ligand_source(library_key)
        if not curated:
            return _v1_error("curated_library_missing", "Curated ligand library not found.", 404)

        lig_dir = ensure_subdir(ws, "Ligands")
        source_path = curated["path"]
        target_path = lig_dir / source_path.name
        shutil.copy2(source_path, target_path)

        result = {
            "accepted_files": [target_path.name],
            "accepted_count": 1,
            "ignored_files": [],
            "warnings": [],
            "is_csv": True,
            "filetypes": [".csv"],
            "ligands_root": str(lig_dir),
            "headers": curated["headers"],
            "suggested_smiles_col": curated["suggested_smiles_col"],
            "suggested_id_col": curated["suggested_id_col"],
            "curated_library": {
                "key": curated["key"],
                "label": curated["label"],
                "description": curated["description"],
            },
        }

        st = _load_state(ws)
        st["ligands_uploaded"] = True
        st["ligand_info"] = {"upload_mode": "curated", "filename": source_path.name, **result}
        _save_state(ws, st)
        return _v1_ok(st["ligand_info"], warnings=result.get("warnings", []))

    @app.post("/api/v1/workspaces/<jobname>/ligands/extract")
    @login_required
    def api_v1_ligands_extract(jobname: str):
        ws = _ws(jobname)
        if not ws.exists():
            return _v1_error("workspace_missing", f"Workspace {jobname} does not exist.", 404)
        payload = _json_payload()
        rel = (payload.get("receptor") or payload.get("rel") or "").strip()
        if not rel:
            st = _load_state(ws)
            receptors = st.get("receptors", [])
            if len(receptors) == 1:
                rel = receptors[0].get("rel", "")
        if not rel:
            return _v1_error("receptor_required", "Provide receptor or rel when extracting a bound ligand.", 400)
        selection = {
            "resname": payload.get("resname") or payload.get("het") or payload.get("ligand"),
            "chain": payload.get("chain"),
            "resi": payload.get("resi"),
            "insertion_code": payload.get("insertion_code") or payload.get("icode"),
        }
        try:
            extracted = _extract_bound_ligand_sdf(ws, rel, selection, requested_name=(payload.get("filename") or ""))
        except CenterResolutionError as exc:
            return _v1_error(exc.error, exc.message, exc.status_code, exc.details)

        lig_dir = ensure_subdir(ws, "Ligands")
        info = _ligand_files_metadata(lig_dir, "extracted", extracted["target_name"], source=extracted["source"])
        st = _load_state(ws)
        st["ligands_uploaded"] = True
        st["ligand_info"] = info
        _save_state(ws, st)
        return _v1_ok({"extracted": extracted, "ligand_info": info})

    @app.get("/api/v1/workspaces/<jobname>/ligands")
    @login_required
    def api_v1_ligands_list(jobname: str):
        ws = _ws(jobname)
        if not ws.exists():
            return _v1_error("workspace_missing", f"Workspace {jobname} does not exist.", 404)
        lig_dir = ws / "Ligands"
        files = [str(p.relative_to(lig_dir)) for p in sorted(lig_dir.rglob("*")) if p.is_file()] if lig_dir.exists() else []
        return _v1_ok({"ligands": files, "ligand_info": _load_state(ws).get("ligand_info") or {}})

    @app.post("/api/v1/workspaces/<jobname>/build")
    @login_required
    def api_v1_build(jobname: str):
        payload = _json_payload()
        ws = _ws(jobname)
        if not ws.exists():
            return _v1_error("workspace_missing", f"Workspace {jobname} does not exist.", 404)
        package_opts = payload.get("package") if isinstance(payload.get("package"), dict) else payload
        try:
            data, warnings = _build_workspace_package_for_api(jobname, ws, package_opts)
            return _v1_ok(data, warnings=warnings)
        except CenterResolutionError as exc:
            return _v1_error(exc.error, exc.message, exc.status_code, exc.details)

    @app.get("/api/v1/workspaces/<jobname>/artifacts")
    @login_required
    def api_v1_artifacts(jobname: str):
        ws = _ws(jobname)
        if not ws.exists():
            return _v1_error("workspace_missing", f"Workspace {jobname} does not exist.", 404)
        zips = sorted(ws.glob("*.zip"), key=lambda p: p.stat().st_mtime, reverse=True)
        return _v1_ok({"artifacts": [{"name": p.name, "path": str(p), "download_url": url_for("download", path=str(p))} for p in zips]})

    @app.get("/api/v1/workspaces/<jobname>/download")
    @login_required
    def api_v1_download(jobname: str):
        ws = _ws(jobname)
        if not ws.exists():
            return _v1_error("workspace_missing", f"Workspace {jobname} does not exist.", 404)
        requested = request.args.get("path", "")
        if requested:
            p = Path(requested)
            if not p.is_absolute():
                p = ws / requested
        else:
            zips = sorted(ws.glob("*.zip"), key=lambda item: item.stat().st_mtime, reverse=True)
            p = zips[0] if zips else Path()
        try:
            resolved = p.resolve()
            if not str(resolved).startswith(str(ws.resolve())) or not resolved.exists():
                return _v1_error("artifact_not_found", "No matching downloadable artifact was found.", 404)
            return send_file(resolved, as_attachment=True, download_name=resolved.name)
        except Exception:
            return _v1_error("artifact_not_found", "No matching downloadable artifact was found.", 404)

    @app.post("/api/v1/headless/package")
    @login_required
    def api_v1_headless_package():
        payload = _json_payload()
        jobname = ""
        try:
            jobname, ws, reused = _new_jobname(
                payload.get("workspace_name") or payload.get("jobname") or "",
                bool(payload.get("reuse", True)),
            )
            if not reused:
                _save_state(ws, _initial_state())

            rel = _headless_receptor_for_api(payload, jobname, ws)
            center_payload = payload.get("center") if isinstance(payload.get("center"), dict) else {}
            bound_selection = _selection_from_bound_ligand(payload)
            center_method = (center_payload.get("method") or "same_as_bound_ligand").strip().lower()
            if center_method in {"same_as_bound_ligand", "bound_ligand", "ligand", "het", "hetatm"}:
                if not bound_selection.get("resname"):
                    raise CenterResolutionError("bound_ligand_required", "Provide bound_ligand.resname, het, or ligand.")
                save_center_payload = {
                    "method": "hetatm",
                    "receptor": rel,
                    "het": bound_selection.get("resname"),
                    "chain": bound_selection.get("chain"),
                    "resi": bound_selection.get("resi"),
                    "insertion_code": bound_selection.get("insertion_code"),
                    "size": center_payload.get("size") or payload.get("size") or 20,
                }
            elif center_method == "xyz":
                save_center_payload = {
                    "method": "xyz",
                    "receptor": rel,
                    "center": center_payload.get("center") or payload.get("center_xyz"),
                    "size": center_payload.get("size") or payload.get("size") or 20,
                }
            else:
                save_center_payload = {**center_payload, "receptor": center_payload.get("receptor") or rel}

            center_result, _center_rel, _src = _resolve_center_payload(jobname, save_center_payload)
            st = _load_state(ws)
            _upsert_center_row(ws, st, _receptor_pdbqt_name(rel), tuple(center_result["center"]), center_result["size"])
            for receptor in st.get("receptors", []):
                if receptor.get("rel") == rel:
                    receptor["status"] = "centered"
            _save_state(ws, st)

            ligand_payload = payload.get("ligand") if isinstance(payload.get("ligand"), dict) else {}
            ligand_source = (ligand_payload.get("source") or "").strip().lower()
            ligand_info: Dict[str, Any] = {}
            extracted: Dict[str, Any] = {}
            if ligand_source in {"", "bound", "bound_ligand", "hetatm"} and bound_selection.get("resname"):
                extracted = _extract_bound_ligand_sdf(
                    ws,
                    rel,
                    bound_selection,
                    requested_name=(bound_selection.get("filename") or ""),
                )
                lig_dir = ensure_subdir(ws, "Ligands")
                ligand_info = _ligand_files_metadata(lig_dir, "extracted", extracted["target_name"], source=extracted["source"])
                st = _load_state(ws)
                st["ligands_uploaded"] = True
                st["ligand_info"] = ligand_info
                _save_state(ws, st)
            elif ligand_source == "curated":
                ligand_info = _apply_curated_ligands_for_api(ws, ligand_payload.get("library") or ligand_payload.get("library_key") or "")
            elif _load_state(ws).get("ligands_uploaded"):
                ligand_info = _load_state(ws).get("ligand_info") or {}
            else:
                raise CenterResolutionError(
                    "ligands_missing",
                    "Provide ligand.source=bound_ligand, ligand.source=curated, or upload ligands with the staged API first.",
                )

            prep_payload = payload.get("prep") if isinstance(payload.get("prep"), dict) else {}
            prep_result: Dict[str, Any] = {}
            if prep_payload.get("run", True) is not False:
                prep_defaults = {"remove_hets": "all", "remove_chains": [], "altloc": "collapse"}
                prep_result = _prepare_workspace_receptors_for_api(jobname, ws, {**prep_defaults, **prep_payload})

            package_payload = payload.get("package") if isinstance(payload.get("package"), dict) else {}
            built, warnings = _build_workspace_package_for_api(jobname, ws, package_payload)
            summary = _summary_data(jobname, ws)
            return _v1_ok(
                {
                    "jobname": jobname,
                    "workspace": str(ws),
                    "receptor_rel": rel,
                    "center": center_result,
                    "extracted": extracted,
                    "ligand_info": ligand_info,
                    "prep": prep_result,
                    "artifact": built,
                    "summary": summary,
                },
                warnings=warnings,
                status=201 if not reused else 200,
            )
        except CenterResolutionError as exc:
            details = {**exc.details}
            if jobname:
                details.setdefault("jobname", jobname)
            return _v1_error(exc.error, exc.message, exc.status_code, details)


    # ---------- DOWNLOAD ----------
    @app.get("/download")
    @login_required
    def download():
        path = request.args.get("path", "")
        p = Path(path)
        if not p.exists():
            return ("not found", 404)
        return send_file(p, as_attachment=True, download_name=p.name)

    return app


if __name__ == "__main__":
    app = create_app()
    app.run(host="0.0.0.0", port=5050, debug=True)
