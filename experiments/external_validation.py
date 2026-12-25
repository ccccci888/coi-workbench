"""Public-sequence provenance audit and frozen cross-source verification, isolated from prior runs."""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import argparse
import hashlib
import io
import json
from pathlib import Path
import re
import shutil
import tempfile
import time
from threading import Lock
from urllib.parse import urlencode
from urllib.request import Request, urlopen

from Bio import SeqIO
from Bio.Seq import Seq
import joblib
import numpy as np

import reference_coverage as coverage
from fishbarcode.baseline import digest, executable, invoke, OUT_FIELDS
from fishbarcode.data import load_barcodes, save_json, read_specimens, sequence_group, write_tsv
from fishbarcode.split import order_key
from fishbarcode.hardcases import read_complete_pools, compact_prediction
from fishbarcode.policy import Thresholds, guarded_decision
from fishbarcode.experiment import metrics

ROOT = Path("artifacts/external_validation")
RAW = Path("data/raw/external_ncbi")
PROTOCOL = Path("experiments/external_validation_protocol.json")
read = coverage.read
REQUEST_LOCK = Lock()
LAST_REQUEST = 0.0


def prepare():
    protocol = read(PROTOCOL)
    inputs = {"protocol": digest(PROTOCOL), "frozen_training": digest(coverage.ROOT / "training_manifest.json"),
              "coverage_panel": digest(coverage.ROOT / "panel_manifest.json")}
    frozen = read(coverage.ROOT / "training_manifest.json")
    for name, definition in frozen["models"].items():
        path = coverage.ROOT / "models" / f"{name}.joblib"
        assert digest(path) == definition["model_sha256"]
        inputs[name] = digest(path)
    known = {row.species for row in load_barcodes(coverage.ROOT / "ref4/reference")}
    unknown = {species for species, status in read(coverage.ROOT / "panel_manifest.json")["validation_species_status"].items() if status == "unknown"}
    assert len(known) == 66 and len(unknown) == 30 and not known & unknown
    for size in [2, 4]:
        for filename in ["sequences.fasta", "metadata.tsv"]:
            inputs[f"ref{size}/{filename}"] = digest(coverage.ROOT / f"ref{size}/reference" / filename)
    destination = ROOT / "retrieval_manifest.json"
    if destination.exists():
        saved = read(destination)
        assert saved["inputs"] == inputs, "Frozen external experiment input changed"
        return saved
    targets = {species: "known" if species in known else "unknown" for species in sorted(known | unknown)}
    result = {"protocol": protocol, "inputs": inputs, "targets": targets, "known_species": len(known), "unknown_species": len(unknown)}
    save_json(destination, result)
    save_json(ROOT / "protocol_snapshot.json", protocol)
    return result


def request_cached(endpoint, params, destination):
    global LAST_REQUEST
    destination = Path(destination)
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/" + endpoint + "?" + urlencode({**params, "tool": "fishbarcode_course_research"})
    sidecar = destination.with_suffix(destination.suffix + ".source.json")
    if destination.exists():
        saved = read(sidecar)
        assert saved["url"] == url and saved["sha256"] == digest(destination)
        return destination.read_text(encoding="utf-8")
    destination.parent.mkdir(parents=True, exist_ok=True)
    last = None
    for attempt in range(3):
        try:
            with REQUEST_LOCK:
                delay = max(0, .55 - (time.monotonic() - LAST_REQUEST))
                if delay:
                    time.sleep(delay)
                LAST_REQUEST = time.monotonic()
            with urlopen(Request(url, headers={"User-Agent": "FishBarcodeResearch/0.1", "Accept": "*/*"}), timeout=35) as response:
                data = response.read()
            text = data.decode("utf-8")
            if endpoint == "esearch.fcgi":
                result = json.loads(text)
                assert "esearchresult" in result and "ERROR" not in result
            else:
                assert text.startswith("LOCUS") and text.rstrip().endswith("//"), "Invalid GenBank response"
            destination.write_bytes(data)
            save_json(sidecar, {"url": url, "retrieved_at_utc": datetime.now(timezone.utc).isoformat(), "sha256": digest(destination), "bytes": len(data)})
            return text
        except Exception as error:
            last = error
            if attempt < 2:
                time.sleep(2 ** attempt)
    raise RuntimeError(f"Public fetch failed for {endpoint}: {type(last).__name__}: {last}")


def retrieve_species(species):
    slug = species.replace(" ", "_")
    term = f'"{species}"[Organism] AND (COI[Gene] OR CO1[Gene] OR COX1[Gene] OR "cytochrome c oxidase subunit I"[Title] OR "cytochrome oxidase subunit I"[Title]) AND 500:800[SLEN] NOT unverified[Title] NOT pseudogene[Title]'
    search = json.loads(request_cached("esearch.fcgi", {"db": "nuccore", "term": term, "retmax": 80, "retmode": "json"}, RAW / f"{slug}.search.json"))["esearchresult"]
    ids = search["idlist"]
    records = []
    if ids:
        text = request_cached("efetch.fcgi", {"db": "nuccore", "id": ",".join(ids), "rettype": "gbwithparts", "retmode": "text"}, RAW / f"{slug}.gb")
        records = list(SeqIO.parse(io.StringIO(text), "genbank"))
    return {"species": species, "available_search_count": int(search["count"]), "requested_records": len(ids), "downloaded_records": len(records)}


def download(probe=False):
    manifest = prepare()
    targets = ["Euthynnus affinis"] if probe else sorted(manifest["targets"])
    outputs, failures = [], []
    with ThreadPoolExecutor(max_workers=4) as pool:
        futures = {pool.submit(retrieve_species, species): species for species in targets}
        for future in as_completed(futures):
            species = futures[future]
            try:
                outcome = future.result()
                outputs.append(outcome)
                print(f"{len(outputs)}/{len(targets)} {species}: {outcome['downloaded_records']} public records", flush=True)
            except Exception as error:
                failures.append({"species": species, "error": str(error)})
                print(f"Fetch failed: {species}: {error}", flush=True)
    outputs.sort(key=lambda row: row["species"])
    failures.sort(key=lambda row: row["species"])
    destination = ROOT / ("probe.json" if probe else "download_manifest.json")
    result = {"retrieval_manifest_sha256": digest(ROOT / "retrieval_manifest.json"), "completed_species": outputs, "failures": failures,
              "target_count": len(targets), "complete": len(outputs) == len(targets), "predictions_computed": False}
    save_json(destination, result)
    return {"completed_species": len(outputs), "failures": failures, "records": sum(row["downloaded_records"] for row in outputs)}


def normalized_identifier(value):
    token = re.sub(r"[^A-Z0-9]", "", str(value).upper())
    return token if len(token) >= 6 and any(c.isalpha() for c in token) and any(c.isdigit() for c in token) else ""


def identifier_aliases(value):
    values = {normalized_identifier(value)}
    cleaned = re.sub(r"\b(?:CSIRO|ANFC)\b", "", str(value), flags=re.I)
    values.add(normalized_identifier(cleaned))
    values.add(normalized_identifier(str(value).split(":")[-1]))
    return values - {""}


class ExactOverlapIndex:
    """Candidate seeds every 100 nt detect exact containment >=500 nt in either direction."""
    def __init__(self, sequences):
        self.sequences = sequences
        self.seeds = defaultdict(set)
        for i, sequence in enumerate(sequences):
            if len(sequence) < 32:
                continue
            for start in range(0, len(sequence) - 31, 100):
                self.seeds[sequence[start:start + 32]].add(i)

    def overlaps(self, query):
        for strand in [query, str(Seq(query).reverse_complement())]:
            possible = set()
            for start in range(len(strand) - 31):
                possible.update(self.seeds.get(strand[start:start + 32], ()))
            for i in possible:
                other = self.sequences[i]
                if strand in other or other in strand:
                    return True
        return False


def source_exclusions():
    table = read_specimens(Path("data/raw/DS-AUSDDP_specimen_sheets.xlsx"))
    accessions, identifiers = set(), set()
    for row in table.values():
        for acc in re.findall(r"\b[A-Z]{1,4}_?\d{5,10}(?:\.\d+)?\b", str(row.get("COI-5P Accession", ""))):
            accessions.add(acc.split(".")[0])
        for key in ["Process ID", "Sample ID", "Field ID", "Catalog Num"]:
            identifiers.update(identifier_aliases(row.get(key, "")))
    originals = [str(row.seq).upper().replace("-", "").replace(".", "")
                 for row in SeqIO.parse("data/raw/DS-AUSDDP_COIsequences_Process_SampleID.fas", "fasta")]
    # Only comparable barcode-length originals can establish >=500 nt full containment.
    originals = sorted({seq for seq in originals if len(seq) >= 500})
    return accessions, identifiers, ExactOverlapIndex(originals)


def marker_features(record):
    hits = []
    names = {"coi", "co1", "cox1", "coxi", "mtco1", "mtcox1", "cytochromecoxidasesubuniti", "cytochromecoxidasesubunit1", "cytochromeoxidasesubuniti", "cytochromeoxidasesubunit1"}
    for feature in record.features:
        if feature.type not in {"CDS", "gene"}:
            continue
        labels = feature.qualifiers.get("gene", []) + feature.qualifiers.get("product", [])
        if not any(re.sub(r"[^a-z0-9]", "", label.lower()) in names for label in labels):
            continue
        sequence = str(feature.extract(record.seq)).upper()
        if 500 <= len(sequence) <= 800 and len(sequence) / len(record.seq) >= .9:
            hits.append((feature, sequence))
    cds = [hit for hit in hits if hit[0].type == "CDS"]
    return cds if cds else hits


def publication_records(record):
    result = []
    for reference in record.annotations.get("references", []):
        title, journal, pmid = reference.title.strip(), reference.journal.strip(), reference.pubmed_id.strip()
        if not title or title.lower() == "direct submission" or "unpublished" in journal.lower() or journal.lower().startswith("submitted"):
            continue
        if not pmid and not journal:
            continue
        key = "PMID:" + pmid if pmid else "TITLE:" + hashlib.sha256((title.lower() + journal.lower()).encode()).hexdigest()[:20]
        result.append({"study_key": key, "title": title, "authors": reference.authors, "journal": journal, "pmid": pmid})
    return result


def record_candidate(record, target, targets, original_accessions, original_identifiers, overlap):
    reasons = []
    organism = record.annotations.get("organism", "")
    source_features = [feature for feature in record.features if feature.type == "source"]
    qualifiers = source_features[0].qualifiers if source_features else {}
    country = (qualifiers.get("geo_loc_name") or qualifiers.get("country") or [""])[0]
    vouchers = qualifiers.get("specimen_voucher", []) + qualifiers.get("isolate", []) + qualifiers.get("bio_material", [])
    source_ids = set().union(*(identifier_aliases(v) for v in vouchers)) if vouchers else set()
    if organism != target or organism not in targets:
        reasons.append("organism_not_exact_target")
    if not country:
        reasons.append("missing_country")
    elif country.split(":")[0].strip().lower() == "australia":
        reasons.append("australian_source")
    if record.id.split(".")[0] in original_accessions:
        reasons.append("original_csiro_accession")
    if source_ids & original_identifiers:
        reasons.append("original_csiro_specimen_identifier")
    references = record.annotations.get("references", [])
    source_text = " ".join([record.description, str(qualifiers), *[ref.authors + " " + ref.journal + " " + ref.title for ref in references]])
    if re.search(r"\bCSIRO\b|\bANFC\b|Australian National Fish Collection", source_text, flags=re.I):
        reasons.append("csiro_source_metadata")
    if any(re.search(r"\b(?:Appleyard|Ward|Pogonoski|Deagle|Last|Holmes)\s*,", ref.authors, flags=re.I) for ref in references):
        reasons.append("original_collection_author_overlap")
    publications = publication_records(record)
    if not publications:
        reasons.append("no_published_study")
    features = marker_features(record)
    unique_sequences = {seq for feature, seq in features}
    if len(unique_sequences) != 1:
        reasons.append("missing_or_ambiguous_annotated_coi")
    sequence = next(iter(unique_sequences)) if len(unique_sequences) == 1 else ""
    if sequence and (set(sequence) - set("ACGTRYSWKMBDHVN") or sum(base not in "ACGT" for base in sequence) / len(sequence) > .01):
        reasons.append("invalid_or_excess_ambiguity")
    if not reasons and overlap.overlaps(sequence):
        reasons.append("exact_or_contained_original_sequence")
    publications.sort(key=lambda ref: ref["study_key"])
    row = {"accession": record.id, "target_species": target, "source_organism": organism, "known_status": targets[target],
           "country": country, "voucher": ";".join(vouchers), "source_identifiers": sorted(source_ids),
           "sequence": sequence, "query_length": len(sequence), "sequence_group": sequence_group(sequence) if sequence else "",
           "publication": publications[0] if publications else None, "all_publications": publications,
           "source_url": f"https://www.ncbi.nlm.nih.gov/nuccore/{record.id}", "reasons": reasons}
    return row


def curate():
    manifest = prepare()
    downloaded = read(ROOT / "download_manifest.json")
    assert downloaded["complete"], "Complete retrieval or document missing targets before freezing curation"
    destination = ROOT / "panel_manifest.json"
    if destination.exists():
        frozen = read(destination)
        assert frozen["retrieval_manifest_sha256"] == digest(ROOT / "retrieval_manifest.json")
        assert frozen["download_manifest_sha256"] == digest(ROOT / "download_manifest.json")
        for path, checksum in frozen["raw_input_sha256"].items():
            assert digest(Path(path)) == checksum
        for name, checksum in frozen["file_sha256"].items():
            assert digest(ROOT / name) == checksum
        return frozen
    original_accessions, original_ids, overlap = source_exclusions()
    candidates, raw_inputs = [], {}
    for target in manifest["targets"]:
        path = RAW / (target.replace(" ", "_") + ".gb")
        search = RAW / (target.replace(" ", "_") + ".search.json")
        raw_inputs[search.as_posix()] = digest(search)
        if not path.exists():
            continue
        raw_inputs[path.as_posix()] = digest(path)
        for record in SeqIO.parse(path, "genbank"):
            candidates.append(record_candidate(record, target, manifest["targets"], original_accessions, original_ids, overlap))
    clean = [row for row in candidates if not row["reasons"]]
    parents = list(range(len(clean)))
    def find(i):
        while parents[i] != i:
            parents[i] = parents[parents[i]]
            i = parents[i]
        return i
    seen = {}
    for i, row in enumerate(clean):
        for key in [("sequence", row["sequence_group"]), *[("specimen", token) for token in row["source_identifiers"]]]:
            if key in seen:
                parents[find(i)] = find(seen[key])
            else:
                seen[key] = i
    groups = defaultdict(list)
    for i, row in enumerate(clean):
        groups[find(i)].append(row)
    representatives = defaultdict(list)
    for rows in groups.values():
        if len({row["source_organism"] for row in rows}) > 1:
            for row in rows:
                row["reasons"].append("external_cross_species_sequence_or_specimen_conflict")
            continue
        rows.sort(key=lambda row: order_key(manifest["protocol"]["seed"], "record:" + row["accession"]))
        representative = rows[0]
        representative["group_members"] = sorted(row["accession"] for row in rows)
        representatives[representative["source_organism"]].append(representative)
        for row in rows[1:]:
            row["reasons"].append("external_duplicate_group")
    selected = []
    for species, rows in sorted(representatives.items()):
        rows.sort(key=lambda row: order_key(manifest["protocol"]["seed"], "select:" + row["sequence_group"]))
        used_studies = set()
        count = 0
        for row in rows:
            studies = {reference["study_key"] for reference in row["all_publications"]}
            if studies & used_studies:
                row["reasons"].append("same_species_study_cap")
            elif count >= 3:
                row["reasons"].append("species_cap")
            else:
                used_studies.update(studies)
                selected.append(row)
                count += 1
    rows = []
    known_genera = {species.split()[0] for species, status in manifest["targets"].items() if status == "known"}
    for row in selected:
        accession = row["accession"]
        genus = row["source_organism"].split()[0]
        rows.append({"query_id": accession, "parent_id": accession, "species": row["source_organism"], "genus": genus,
                     "known_status": row["known_status"], "unknown_stratum": "known" if row["known_status"] == "known" else "congeneric_unknown" if genus in known_genera else "novel_genus_unknown",
                     "fold": "external", "scenario": "native", "query_length": row["query_length"], "sequence_group": row["sequence_group"],
                     "country": row["country"], "voucher": row["voucher"], "study_key": row["publication"]["study_key"],
                     "publication_title": row["publication"]["title"], "publication_journal": row["publication"]["journal"],
                     "publication_authors": row["publication"]["authors"], "pmid": row["publication"]["pmid"], "source_url": row["source_url"]})
    save_json(ROOT / "candidates.json", candidates)
    save_json(ROOT / "accepted_sources.json", selected)
    write_tsv(ROOT / "native_queries.tsv", rows)
    with (ROOT / "native_queries.fasta").open("w", encoding="ascii", newline="\n") as handle:
        for row in selected:
            handle.write(f">{row['accession']}\n{row['sequence']}\n")
    write_tsv(ROOT / "eligibility.tsv", [{key: (";".join(value) if key == "reasons" else value) for key, value in row.items()
                                         if key in {"accession", "target_species", "source_organism", "known_status", "country", "voucher", "query_length", "source_url", "reasons"}} for row in candidates])
    by_species = Counter(row["species"] for row in rows)
    result = {"retrieval_manifest_sha256": digest(ROOT / "retrieval_manifest.json"), "download_manifest_sha256": digest(ROOT / "download_manifest.json"),
              "raw_input_sha256": raw_inputs, "original_csiro_accession_count": len(original_accessions), "original_specimen_identifiers": len(original_ids),
              "candidate_records": len(candidates), "selected_records": len(rows), "known_records": sum(row["known_status"] == "known" for row in rows),
              "unknown_records": sum(row["known_status"] == "unknown" for row in rows), "known_species": len({row["species"] for row in rows if row["known_status"] == "known"}),
              "unknown_species": len({row["species"] for row in rows if row["known_status"] == "unknown"}), "genera": len({row["genus"] for row in rows}),
              "studies": len({reference["study_key"] for row in selected for reference in row["all_publications"]}),
              "countries": sorted({row["country"].split(":")[0] for row in rows}), "unrepresented_targets": [s for s in manifest["targets"] if s not in by_species],
              "exclusion_reason_counts": dict(Counter(reason for row in candidates for reason in row["reasons"])),
              "predictions_computed": False, "file_sha256": {name: digest(ROOT / name) for name in ["candidates.json", "accepted_sources.json", "native_queries.tsv", "native_queries.fasta", "eligibility.tsv"]}}
    result["original_input_sha256"] = {name: digest(Path(name)) for name in ["data/raw/DS-AUSDDP_specimen_sheets.xlsx", "data/raw/DS-AUSDDP_COIsequences_Process_SampleID.fas"]}
    shutil.copyfile(__file__, ROOT / "curation_snapshot.py")
    result["curation_runner_sha256"] = digest(ROOT / "curation_snapshot.py")
    save_json(destination, result)
    return {key: result[key] for key in ["candidate_records", "selected_records", "known_records", "unknown_records", "known_species", "unknown_species", "genera", "studies", "countries", "exclusion_reason_counts"]}


def search():
    curate()
    panel = read(ROOT / "panel_manifest.json")
    assert panel["selected_records"] > 0, "No eligible external records; report feasibility limits"
    times = {}
    for size in [2, 4]:
        output = ROOT / f"ref{size}/search"
        record = output / "run.json"
        if record.exists():
            saved = read(record)
            assert saved["panel_sha256"] == digest(ROOT / "panel_manifest.json") and saved["hits_sha256"] == digest(output / "hits.tsv")
            times[str(size)] = saved["elapsed_seconds"]
            continue
        database = coverage.ROOT / f"ref{size}/blastdb/reference"
        build = read(database.with_suffix(".build.json"))
        reference = coverage.ROOT / f"ref{size}/reference"
        assert build["reference_sha256"] == digest(reference / "sequences.fasta")
        program = executable("blastn")
        command = [program, "-task", "blastn", "-query", "queries.fasta", "-db", "reference", "-out", "hits.tsv",
                   "-outfmt", "6 " + " ".join(OUT_FIELDS), "-word_size", "7", "-dust", "no", "-soft_masking", "false", "-strand", "both",
                   "-evalue", "1e-5", "-max_hsps", "1", "-max_target_seqs", str(66 * size), "-num_threads", "2"]
        output.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="fish-external-") as temporary:
            stage = Path(temporary)
            shutil.copyfile(ROOT / "native_queries.fasta", stage / "queries.fasta")
            for item in build["database_files"]:
                path = database.parent / item["filename"]
                assert digest(path) == item["sha256"]
                shutil.copyfile(path, stage / item["filename"])
            started = time.perf_counter()
            invoke(command, timeout=600, cwd=stage)
            elapsed = time.perf_counter() - started
            shutil.copyfile(stage / "hits.tsv", output / "hits.tsv")
        save_json(record, {"command": [Path(program).name, *command[1:]], "version": invoke([program, "-version"]).strip(),
                           "panel_sha256": digest(ROOT / "panel_manifest.json"), "query_sha256": digest(ROOT / "native_queries.fasta"),
                           "reference_sha256": digest(reference / "sequences.fasta"), "hits_sha256": digest(output / "hits.tsv"), "elapsed_seconds": elapsed})
        times[str(size)] = elapsed
    return times


def features():
    prepare()
    curate()
    inputs = {"panel": digest(ROOT / "panel_manifest.json"), "runner": digest(Path(__file__)),
              "coverage_runner": digest(Path("experiments/reference_coverage.py")), "pilot_runner": digest(Path("experiments/learned_pilot.py"))}
    for size in [2, 4]:
        saved = read(ROOT / f"ref{size}/search/run.json")
        assert saved["hits_sha256"] == digest(ROOT / f"ref{size}/search/hits.tsv") and saved["panel_sha256"] == digest(ROOT / "panel_manifest.json")
        inputs[f"search{size}"] = digest(ROOT / f"ref{size}/search/run.json")
    destination = ROOT / "feature_manifest.json"
    if destination.exists():
        frozen = read(destination)
        assert frozen["inputs"] == inputs
        for name, checksum in frozen["file_sha256"].items():
            assert digest(ROOT / name) == checksum
        return frozen
    rows = coverage.evidence.tsv(ROOT / "native_queries.tsv")
    for row in rows:
        row["query_length"] = int(row["query_length"])
    seqs = {row.id: str(row.seq) for row in SeqIO.parse(ROOT / "native_queries.fasta", "fasta")}
    files = []
    cfg = coverage.config()
    for size in [2, 4]:
        directory = ROOT / f"ref{size}"
        reference = coverage.ROOT / f"ref{size}/reference"
        pools = read_complete_pools(directory / "search/hits.tsv", {row["query_id"]: row for row in rows}, reference)
        references = defaultdict(list)
        for row in load_barcodes(reference):
            references[row.species].append(row.process_id)
        needed = {identifier: {ref for hit in pred["candidates"][:2] for ref in references[hit["species"]]} for identifier, pred in pools.items()}
        hsps, projected = {}, {}
        with (directory / "search/hits.tsv").open(encoding="utf-8") as handle:
            for line in handle:
                early = line.split("\t", 2)
                identifier, subject = early[0], early[1].removeprefix("lcl|")
                if subject not in needed[identifier]:
                    continue
                raw = dict(zip(OUT_FIELDS, line.rstrip("\n").split("\t"), strict=True))
                hsp = {key: raw[key] for key in ["qstart", "qend", "qseq", "sseq"]}
                hsps[(identifier, subject)] = hsp
                projected[(identifier, subject)] = coverage.pilot.project_reference(hsp)
        prepared = []
        for row in rows:
            identifier = row["query_id"]
            prediction = pools[identifier]
            top = prediction["candidates"][:2]
            best = [hsps.get((identifier, hit["reference_id"])) for hit in top] + [None] * (2 - len(top))
            maps = [[projected.get((identifier, ref)) for ref in references[hit["species"]]] for hit in top]
            maps += [[]] * (2 - len(maps))
            values = {**coverage.pilot.extract_features(prediction, *best, cfg), **coverage.reference_features(seqs[identifier], maps[0], maps[1], size, cfg)}
            assert np.isfinite(list(values.values())).all()
            compact = compact_prediction(prediction)
            compact["candidates"] = compact["candidates"][:10]
            prepared.append({**row, "features": values, "prediction": compact, "eligible": guarded_decision(prediction, Thresholds(0, 0))["assigned_species"] is not None,
                             "top_species": top[0]["species"] if top else None})
        save_json(directory / "features.json", prepared)
        files.append(f"ref{size}/features.json")
    result = {"inputs": inputs, "file_sha256": {name: digest(ROOT / name) for name in files}, "supervised_targets_computed": False}
    save_json(destination, result)
    return result


def genus_bootstrap(a, b, protocol):
    by_b = {row["query_id"]: row for row in b}
    assert set(by_b) == {row["query_id"] for row in a}
    groups = defaultdict(list)
    for left in a:
        right = by_b[left["query_id"]]
        assert left["species"] == right["species"] and left["known_status"] == right["known_status"]
        known = left["known_status"] == "known"
        delta = (int(left["assigned_species"] == left["species"]) - int(right["assigned_species"] == right["species"])) if known else (
            int(left["assigned_species"] is None) - int(right["assigned_species"] is None))
        groups[(left["genus"], left["known_status"], left["species"])].append(delta)
    clusters = defaultdict(lambda: defaultdict(list))
    for (genus, status, species), values in groups.items():
        clusters[genus][status].append(float(np.mean(values)))
    strata = defaultdict(list)
    for genus, values in clusters.items():
        strata[tuple(sorted(values))].append(genus)
    if not any("known" in statuses for statuses in strata) or not any("unknown" in statuses for statuses in strata):
        return {"estimable": False, "reason": "Both known and unknown species required"}
    rng = np.random.default_rng(protocol["seed"])
    draws = []
    for _ in range(protocol["bootstrap_replicates"]):
        sampled = [names[i] for statuses, names in sorted(strata.items()) for i in rng.integers(0, len(names), len(names))]
        rates = [np.mean([value for genus in sampled for value in clusters[genus][status]]) for status in ["known", "unknown"]]
        draws.append(float(.5 * sum(rates)))
    return {"estimable": True, "balanced_utility_difference": metrics(a)["balanced_utility"] - metrics(b)["balanced_utility"],
            "percentile_interval_95": np.quantile(draws, [.025, .975]).tolist(), "replicates": len(draws), "genus_clusters": len(clusters),
            "strata_counts": {"+".join(statuses): len(names) for statuses, names in strata.items()},
            "limitation": "Genus clusters do not eliminate shared-study dependence; selected convenience records, descriptive intervals."}


def evaluate():
    features()
    assert not (ROOT / "summary.json").exists(), "External evaluation is complete; preserve outputs"
    frozen = read(coverage.ROOT / "training_manifest.json")
    protocol = read(PROTOCOL)
    rows = {size: read(ROOT / f"ref{size}/features.json") for size in [2, 4]}
    assert all(row["fold"] == "external" and "target" not in row for values in rows.values() for row in values)
    outputs = {}
    for name, specification in frozen["models"].items():
        size = specification["reference_size"]
        path = coverage.ROOT / "models" / f"{name}.joblib"
        assert digest(path) == specification["model_sha256"]
        bundle = joblib.load(path)
        assert bundle["reference_sha256"] == digest(coverage.ROOT / f"ref{size}/reference/sequences.fasta")
        assert bundle["threshold"] == specification["threshold"]
        x = np.array([[row["features"][key] for key in bundle["features"]] for row in rows[size]])
        scores = coverage.pilot.score_model(bundle["model"], x)
        assert np.isfinite(scores).all()
        decided = coverage.pilot.decision_rows(rows[size], scores, bundle["threshold"])
        for row, source in zip(decided, rows[size], strict=True):
            row.update({key: source[key] for key in ["genus", "study_key", "country"]})
        outputs[name] = decided
    for name, definition in frozen["rules"].items():
        size = int(name[3])
        decided = []
        for row in rows[size]:
            decision = guarded_decision(row["prediction"], Thresholds(definition["identity"], definition["coverage"]))
            decided.append({**{key: row[key] for key in ["query_id", "parent_id", "species", "genus", "known_status", "unknown_stratum", "fold", "scenario", "query_length", "study_key", "country"]}, **decision})
        outputs[name] = decided
    comparisons = {"primary_rf4_vs_rule4": genus_bootstrap(outputs["ref4_rf_base"], outputs["ref4_rule_tuned"], protocol),
                   "secondary_rf4_vs_rf2": genus_bootstrap(outputs["ref4_rf_base"], outputs["ref2_rf_base"], protocol)}
    fields = ["query_id", "parent_id", "species", "genus", "known_status", "unknown_stratum", "fold", "scenario", "query_length", "study_key", "country", "assigned_species", "status", "acceptance_score", "score_threshold"]
    write_tsv(ROOT / "native_decisions.tsv", [{"method": name, **{key: row.get(key, "") for key in fields}} for name, values in outputs.items() for row in values])
    per_species = []
    for name, values in outputs.items():
        for species in sorted({row["species"] for row in values}):
            subset = [row for row in values if row["species"] == species]
            per_species.append({"method": name, "species": species, "known_status": subset[0]["known_status"], "queries": len(subset),
                                "assigned": sum(row["assigned_species"] is not None for row in subset), "correct": sum(row["assigned_species"] == species for row in subset)})
    write_tsv(ROOT / "per_species.tsv", per_species)
    result = {"native": {name: metrics(values) for name, values in outputs.items()}, "comparisons": comparisons,
              "retrieval_manifest_sha256": digest(ROOT / "retrieval_manifest.json"), "panel_manifest_sha256": digest(ROOT / "panel_manifest.json"),
              "feature_manifest_sha256": digest(ROOT / "feature_manifest.json"), "frozen_training_manifest_sha256": digest(coverage.ROOT / "training_manifest.json"),
              "evaluation_runner_sha256": digest(Path(__file__)), "original_final_test_evaluated": False, "model_retraining_or_threshold_retuning": False,
              "output_sha256": {name: digest(ROOT / name) for name in ["native_decisions.tsv", "per_species.tsv"]}, "scope": protocol["scope"]}
    shutil.copyfile(__file__, ROOT / "evaluation_snapshot.py")
    save_json(ROOT / "summary.json", result)
    return {"native": {name: coverage.previous.brief(score) for name, score in result["native"].items()}, "comparisons": comparisons}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("phase", choices=["prepare", "probe", "download", "curate", "search", "features", "evaluate"])
    phase = parser.parse_args().phase
    result = {"prepare": prepare, "probe": lambda: download(probe=True), "download": download, "curate": curate, "search": search, "features": features, "evaluate": evaluate}[phase]()
    if phase == "prepare":
        result = {key: result[key] for key in ["known_species", "unknown_species"]}
    print(json.dumps(result, indent=2), flush=True)
