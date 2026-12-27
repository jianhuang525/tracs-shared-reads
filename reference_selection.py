"""Select only screened candidates using Sourmash gather hash fractions."""
import csv
import math


def select_references(candidates, hits, requested=None, maximum=None):
    candidates = list(dict.fromkeys(candidates))
    if maximum is not None and (isinstance(maximum, bool) or not isinstance(maximum, int) or maximum < 1):
        raise ValueError("--max-references must be a positive integer")
    scores = {}
    hit_rows = {}
    fields = ("f_unique_to_query", "f_match_orig")
    with hits.open(newline="") as handle:
        reader = csv.DictReader(handle)
        if "name" not in (reader.fieldnames or []):
            raise ValueError("Sourmash hits require a name column")
        if maximum is not None and not set(fields).issubset(reader.fieldnames):
            raise ValueError("--max-references requires Sourmash gather columns f_unique_to_query and f_match_orig")
        for row in reader:
            name = row["name"]
            values = []
            for field in fields:
                raw = row.get(field)
                if raw is None or not raw.strip():
                    value = None
                else:
                    try:
                        value = float(raw)
                    except ValueError:
                        raise ValueError(f"Invalid {field} for {name}: {raw!r}") from None
                    if not math.isfinite(value) or value < 0 or (field == "f_unique_to_query" and value > 1):
                        raise ValueError(f"Invalid {field} for {name}: {raw!r}")
                values.append(value)
            values = tuple(values)
            if name in hit_rows and hit_rows[name] != row:
                raise ValueError(f"Conflicting duplicate Sourmash hit name: {name}")
            hit_rows[name] = row
            scores[name] = values
    missing = set(candidates) - scores.keys()
    if missing:
        raise ValueError(f"Candidates absent from Sourmash hits: {sorted(missing)}")
    eligible = candidates
    if requested:
        if set(requested) - set(candidates):
            raise ValueError("Requested reference absent from screened candidates")
        eligible = list(dict.fromkeys(requested))
    ranks = {}
    eligible_set = set(eligible)
    if maximum is not None:
        if any(None in scores[ref] for ref in eligible):
            raise ValueError("--max-references requires both gather scores for every eligible candidate")
        # Python's stable sort preserves original candidate order on exact ties.
        ranked = sorted((ref for ref in candidates if ref in eligible_set),
                        key=lambda ref: (-scores[ref][0], -scores[ref][1]))
        ranks = {ref: rank for rank, ref in enumerate(ranked, 1)}
        selected = ranked[:maximum]
    else:
        selected = eligible[:]
    selected_set = set(selected)
    rows = [{"reference": ref, "candidate_order": order,
             "f_unique_to_query": scores[ref][0], "f_match_orig": scores[ref][1],
             "rank": ranks.get(ref), "retained": ref in selected_set,
             "reason": "retained" if ref in selected_set else
                       "excluded_by_refs" if ref not in eligible_set else "excluded_by_max_references"}
            for order, ref in enumerate(candidates, 1)]
    fractions = [scores[ref][0] for ref in candidates]
    total = sum(fractions) if all(value is not None for value in fractions) else None
    retained = sum(scores[ref][0] for ref in selected) if all(scores[ref][0] is not None for ref in selected) else None
    report = {"max_references": maximum, "requested_refs": requested,
              "input_candidate_count": len(candidates), "eligible_candidate_count": len(eligible),
              "retained_count": len(selected), "selected_references": selected,
              "ranking": ["f_unique_to_query descending", "f_match_orig descending", "original candidate order"],
              "ranking_applied": maximum is not None,
              "score_definition": "Sourmash gather non-overlapping query hash fraction; not read coverage",
              "input_f_unique_to_query_sum": total, "retained_f_unique_to_query_sum": retained,
              "retained_f_unique_to_query_share": retained / total if total and retained is not None else None,
              "candidates": rows}
    return selected, report


def write_selection(directory, report):
    import json
    with (directory / "reference_selection.tsv").open("x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=("reference", "candidate_order", "f_unique_to_query",
                               "f_match_orig", "rank", "retained", "reason"), delimiter="\t")
        writer.writeheader()
        writer.writerows(report["candidates"])
    (directory / "reference_selection.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
