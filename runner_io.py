"""File publication and validation shared by the sample and batch runners."""
import json
import os
from pathlib import Path
import stat
from uuid import uuid4
import warnings


def atomic_json(path, data, *, replace=True):
    path = Path(path)
    temporary = path.with_name(f".{uuid4().hex}.tmp")
    handle = temporary.open("x")
    try:
        with handle:
            json.dump(data, handle, indent=2)
            handle.write("\n")
        if replace:
            temporary.replace(path)
        else:
            # Publish without clobbering even a dangling symlink.
            path.hardlink_to(temporary)
    except BaseException as error:
        try:
            temporary.unlink(missing_ok=True)
        except OSError as diagnostic:
            error.add_note(f"Could not remove {temporary}: {diagnostic!r}")
        raise
    if not replace:
        try:
            temporary.unlink()
        except OSError as diagnostic:
            warnings.warn(f"Published {path}, but could not remove {temporary}: {diagnostic}")


def read_record(path):
    if not stat.S_ISREG(path.lstat().st_mode):
        raise ValueError(f"Expected a regular file: {path}")
    record = json.loads(path.read_text())
    if not isinstance(record, dict):
        raise ValueError(f"Expected a JSON object: {path}")
    return record


def check_link(output, attempt):
    if (not output.is_symlink() or attempt.is_symlink() or not attempt.is_dir()
            or output.resolve(strict=True) != attempt.resolve(strict=True)):
        raise ValueError(f"Expected {output} to link to {attempt}")


def publication_paths(output, attempt):
    return {"output": str(output.parent.resolve(strict=True) / output.name),
            "attempt": str(attempt.resolve(strict=True))}


def computed_record(output, attempt):
    if attempt.is_symlink() or not attempt.is_dir() or os.path.lexists(attempt / "failure.txt"):
        raise ValueError(f"Invalid or failed attempt: {attempt}")
    marker = read_record(attempt / "align.computed")
    if marker.get("publication") != publication_paths(output, attempt):
        raise ValueError("Expected the original work and output paths")
    return marker


def check_manifest(attempt, sample, marker):
    refs = marker.get("references")
    outputs = marker.get("outputs")
    signature = marker.get("provenance")
    selection = marker.get("reference_selection")
    if (not isinstance(refs, list) or not refs
            or not all(isinstance(ref, str) and ref for ref in refs)
            or len(set(refs)) != len(refs)
            or not isinstance(outputs, dict) or set(outputs) != set(refs)
            or not isinstance(signature, dict) or signature.get("sample") != sample
            or not isinstance(selection, dict) or selection.get("selected_references") != refs):
        raise ValueError(f"Incomplete or inconsistent manifest for {sample}")
    saved = read_record(attempt / "provenance.json")
    if saved != {**signature, "reference_selection": selection}:
        raise ValueError(f"Provenance mismatch for {sample}")
    seen = set()
    for ref in refs:
        files = outputs[ref]
        if not isinstance(files, list) or not files:
            raise ValueError(f"Missing output list for {ref}")
        for entry in files:
            name = entry.get("name") if isinstance(entry, dict) else None
            if (not isinstance(name, str) or not name.startswith(sample + "_")
                    or Path(name).name != name or name in seen
                    or type(entry.get("bytes")) is not int):
                raise ValueError(f"Invalid output entry for {ref}: {entry!r}")
            seen.add(name)
            info = (attempt / name).lstat()
            if not stat.S_ISREG(info.st_mode) or info.st_size != entry["bytes"]:
                raise ValueError(f"Invalid file or size for {name}")


def check_published(output, attempt, sample):
    check_link(output, attempt)
    marker = read_record(attempt / "align.complete")
    if marker != computed_record(output, attempt):
        raise ValueError(f"Conflicting computation and publication records for {sample}")
    check_manifest(attempt, sample, marker)
