"""Verified in-process substitution of only the TRACS 1.1.4 counts reader."""
import ast
import hashlib
import inspect
import json
from pathlib import Path
import numpy as np
import os


def create_memfd():
    if hasattr(os, "memfd_create"):
        return os.memfd_create("tracs-counts", flags=os.MFD_CLOEXEC)
    # Some Conda Python builds omit os.memfd_create despite Linux libc support.
    import ctypes
    libc = ctypes.CDLL(None, use_errno=True)
    native = libc.memfd_create
    native.argtypes = (ctypes.c_char_p, ctypes.c_uint)
    native.restype = ctypes.c_int
    fd = native(b"tracs-counts", 1) # MFD_CLOEXEC
    if fd < 0:
        error = ctypes.get_errno()
        raise OSError(error, os.strerror(error))
    return fd

ALIGN_SHA256 = "46d7b433e356dccebfb2af808633640f5b99af4b0cacfc2ac22365d7b6cb6452"


class CountsCapture:
    def __init__(self, path, save_array=False):
        self.path = Path(path)
        self.save_array = save_array
        self.data = {}

    def __call__(self, array, ref, args):
        raw = np.asarray(array, dtype="<f8", order="C")
        self.data = {"reference": ref, "dtype": "<f8", "shape": list(raw.shape),
                     "sha256": hashlib.sha256(memoryview(raw).cast("B")).hexdigest(),
                     "state": "counts_ready"}
        if self.save_array:
            np.save(self.path.with_suffix(".npy"), raw, allow_pickle=False)
        self.write()

    def write(self):
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.path.write_text(json.dumps(self.data, indent=2) + "\n")

    def state(self, state):
        self.data["state"] = state
        self.write()


def verified_align(module, loader=None, capture=None):
    source_path = Path(inspect.getsourcefile(module))
    raw = source_path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != ALIGN_SHA256:
        raise RuntimeError("Unsupported native tracs/align.py SHA256; refusing source substitution")
    source = raw.decode()
    tree = ast.parse(source)
    function = next(node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name == "align")
    loops = [node for node in function.body if isinstance(node, ast.For)]
    loop = next(node for node in loops if any(isinstance(child, ast.Assign) and
        any(isinstance(target, ast.Name) and target.id == "all_counts" for target in child.targets)
        and isinstance(child.value, ast.Dict) for child in node.body))
    first = next(node for node in loop.body if isinstance(node, ast.Assign) and isinstance(node.value, ast.Dict))
    last = next(node for node in loop.body if isinstance(node, ast.Assign) and isinstance(node.value, ast.Call)
        and isinstance(node.value.func, ast.Attribute) and node.value.func.attr == "concatenate")
    lines = source.splitlines(keepends=True)
    changes = []
    if loader is not None:
        changes.append((first.lineno - 1, last.end_lineno, "        all_counts = _counts_loader(ref, args)\n"))
    if capture is not None:
        changes.append((last.end_lineno, last.end_lineno, "        _counts_capture(all_counts, ref, args)\n"))
        reasons = iter(("skip_consensus_coverage", "complete", "skip_insufficient_coverage", "skip_ambiguous_sequence"))
        continues = sorted((node for node in ast.walk(loop) if isinstance(node, ast.Continue)), key=lambda node: node.lineno)
        if len(continues) != 5: # reader, consensus skip/success, coverage skip, ambiguity skip
            raise RuntimeError("Unexpected native skip structure")
        for node, reason in zip(continues[1:], reasons):
            indent = " " * node.col_offset
            changes.append((node.lineno - 1, node.lineno - 1, indent + f'_counts_capture.state("{reason}")\n'))
        # Mark success before native cleanup; skipped references retain their precise reason.
        insertion = '        if _counts_capture.data.get("state") == "counts_ready":\n            _counts_capture.state("complete")\n\n'
        changes.append((loop.end_lineno, loop.end_lineno, insertion))
    for start, end, replacement in sorted(changes, key=lambda value: (value[0], value[1]), reverse=True):
        lines[start:end] = [replacement]
    patched = ast.parse("".join(lines), filename=str(source_path))
    patched_function = next(node for node in patched.body if isinstance(node, ast.FunctionDef) and node.name == "align")
    namespace = dict(module.__dict__)
    namespace.update(_counts_loader=loader, _counts_capture=capture)
    exec(compile(ast.Module(body=[patched_function], type_ignores=[]), str(source_path), "exec"), namespace)
    return namespace["align"]
