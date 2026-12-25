"""Trace the coarse ray-finned/cartilaginous outgroup labels to public NCBI lineages."""
import json
from pathlib import Path
import time
from urllib.parse import urlencode
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET

from Bio import SeqIO
from fishbarcode.data import load_barcodes

root = Path("tools/mature/source_metadata")
genera = {row.genus for row in load_barcodes(Path("artifacts/reference_coverage/ref4/reference"))}
result = {}
for path in sorted(Path("data/raw/external_ncbi").glob("*.gb")):
    for record in SeqIO.parse(path, "genbank"):
        genus = record.annotations.get("organism", "").split()[0]
        target_genus = path.stem.split("_")[0]
        if genus not in genera and target_genus not in genera:
            continue
        lineage = record.annotations.get("taxonomy", [])
        label = "Chondrichthyes" if "Chondrichthyes" in lineage else "Actinopterygii" if any(n in lineage for n in ["Actinopterygii", "Actinopteri"]) else None
        if label:
            key = genus if genus in genera else target_genus
            if key in result:
                assert result[key]["coarse_clade"] == label
            result[key] = {"coarse_clade": label, "source": "GenBank lineage / Entrez query synonym context", "accession": record.id,
                           "record_organism": record.annotations.get("organism"), "query_file": path.name, "lineage": lineage,
                           "note": "Coarse clade only; project genus/species labels are not renamed."}

def get(endpoint, params, path):
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/" + endpoint + "?" + urlencode(params)
    if not path.exists():
        for attempt in range(3):
            try:
                time.sleep(.6 + attempt)
                with urlopen(Request(url, headers={"User-Agent": "FishBarcodeResearch/0.1"}), timeout=35) as response:
                    payload = response.read()
                path.write_bytes(payload)
                break
            except Exception:
                if attempt == 2:
                    raise
        path.with_suffix(path.suffix + ".url.txt").write_text(url, encoding="utf-8")
    return path.read_bytes()

for genus in sorted(genera - set(result)):
    search = json.loads(get("esearch.fcgi", {"db": "taxonomy", "term": f'"{genus}"[All Names]', "retmax": 20, "retmode": "json"}, root / f"taxonomy_{genus}.json"))
    ids = search["esearchresult"]["idlist"]
    assert ids, f"No public taxonomy found for {genus}"
    document = ET.fromstring(get("efetch.fcgi", {"db": "taxonomy", "id": ",".join(ids), "retmode": "xml"}, root / f"taxonomy_{genus}.xml"))
    valid = []
    for taxon in document.findall("Taxon"):
        lineage = [n.findtext("ScientificName") for n in taxon.findall("./LineageEx/Taxon")] + [taxon.findtext("ScientificName")]
        label = "Chondrichthyes" if "Chondrichthyes" in lineage else "Actinopterygii" if any(n in lineage for n in ["Actinopterygii", "Actinopteri"]) else None
        if label:
            valid.append({"coarse_clade": label, "source": "NCBI taxonomy", "taxid": taxon.findtext("TaxId"), "canonical_name": taxon.findtext("ScientificName"), "lineage": lineage})
    assert valid and len({row["coarse_clade"] for row in valid}) == 1
    result[genus] = valid[0]
    print(genus, result[genus]["coarse_clade"], flush=True)
assert set(result) == genera
(root / "genus_lineages.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
print(json.dumps({"genera": len(result), "outgroup": sorted(g for g, row in result.items() if row["coarse_clade"] == "Chondrichthyes")}), flush=True)
