"""Per-worker wall timing, using only native module-local binding replacements."""
from contextlib import contextmanager
import gzip
import inspect
import io
import json
from pathlib import Path
import time
from types import SimpleNamespace


STAGES = ("import", "sort_view", "pileup", "pileup_gzip", "pileup_read_parse", "counts_array_load",
          "prior_fit", "posterior_estimate", "posterior_csv_write", "native_other")


class PostProfile:
    def __init__(self, reference, mode):
        self.started = time.monotonic()
        self.data = {"format": 1, "reference": str(reference), "postprocess_mode": mode,
                     "status": "running", "worker_start_monotonic": self.started,
                     "intervals": [], "sorted_bam_bytes": 0,
                     "gzip_runtime_default": inspect.signature(gzip.open).parameters["compresslevel"].default,
                     "fast_parameters": {"samtools_sort_level": 1, "pileup_gzip_level": 1,
                                         "posterior_gzip_level": 1,
                                         "posterior_buffer_bytes": 1048576} if mode == "fast" else {}}

    def record(self, stage, start, end):
        self.data["intervals"].append({"stage": stage, "start_monotonic": start,
                                       "end_monotonic": end, "seconds": end - start})

    @contextmanager
    def interval(self, stage):
        start = time.monotonic()
        try:
            yield
        finally:
            self.record(stage, start, time.monotonic())

    def timed(self, function, stage):
        def wrapped(*args, **kwargs):
            with self.interval(stage):
                return function(*args, **kwargs)
        return wrapped

    def native_remainder(self, start, end):
        cursor = start
        for interval in sorted(self.data["intervals"], key=lambda item: item["start_monotonic"]):
            if interval["start_monotonic"] < start or interval["end_monotonic"] > end:
                continue
            if interval["start_monotonic"] > cursor:
                self.record("native_other", cursor, interval["start_monotonic"])
            cursor = interval["end_monotonic"]
        if cursor < end:
            self.record("native_other", cursor, end)

    def gzip_proxy(self, native_gzip, mode):
        @contextmanager
        def opened(filename, file_mode="rb", *args, **kwargs):
            posterior = "_posterior_counts_ref_" in str(filename) and file_mode == "wb"
            pileup = str(filename).endswith("_pileup.txt.gz") and file_mode == "rt"
            stage = "posterior_csv_write" if posterior else "pileup_read_parse" if pileup else None
            if stage is None:
                with native_gzip.open(filename, file_mode, *args, **kwargs) as handle:
                    yield handle
                return
            with self.interval(stage):
                if posterior and mode == "fast":
                    kwargs["compresslevel"] = 1
                    with native_gzip.open(filename, file_mode, *args, **kwargs) as compressed:
                        with io.BufferedWriter(compressed, buffer_size=1048576) as buffered:
                            yield buffered
                else:
                    with native_gzip.open(filename, file_mode, *args, **kwargs) as handle:
                        yield handle
        return SimpleNamespace(open=opened)

    def finish(self, path, output, status):
        end = time.monotonic()
        self.data["status"] = status
        self.data["worker_end_monotonic"] = end
        self.data["intervals"].sort(key=lambda item: item["start_monotonic"])
        self.data["seconds"] = {stage: sum(item["seconds"] for item in self.data["intervals"]
                                            if item["stage"] == stage) for stage in STAGES}
        self.data["stage_calls"] = {stage: sum(item["stage"] == stage for item in self.data["intervals"])
                                     for stage in STAGES}
        self.data["seconds"]["worker_total"] = end - self.started
        self.data["scientific_output_bytes"] = sum(item.stat().st_size for item in Path(output).iterdir()
                                                    if item.is_file())
        Path(path).write_text(json.dumps(self.data, indent=2) + "\n")
