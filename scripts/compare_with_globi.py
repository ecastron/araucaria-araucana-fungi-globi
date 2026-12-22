"""Compare this dataset's fungal records with what GloBI already holds for Araucaria araucana.

Queries the GloBI API for all records (observations included) with Araucaria araucana as target,
summarizes them by source dataset, and compares fungal families with interactions.tsv.
Family matching is by name across taxonomies (GloBI paths versus UNITE), so overlap is approximate.
Run from the repository root:  python3 scripts/compare_with_globi.py
"""
import csv, json, urllib.request, collections, datetime

URL = ("https://api.globalbioticinteractions.org/interaction?targetTaxon=Araucaria%20araucana"
       "&includeObservations=true&limit=4096")
req = urllib.request.Request(URL, headers={"User-Agent": "globi-dataset-check/1.0"})
d = json.load(urllib.request.urlopen(req))
existing = [dict(zip(d["columns"], x)) for x in d["data"]]
assert len(existing) < 4096, "raise the limit: the query may be truncated"

def is_fungus(r):
    return " Fungi " in f" {r['source_taxon_path'] or ''} "

def families(path):
    return {p.strip() for p in (path or "").split("|") if p.strip().endswith("aceae")}

def short(title):
    return (title or "unknown")[:80]

fungal = [r for r in existing if is_fungus(r)]
ex_fam = set().union(*(families(r["source_taxon_path"]) for r in fungal))
by_source = collections.Counter(short(r["study_title"]) for r in existing)
by_source_fungal = collections.Counter(short(r["study_title"]) for r in fungal)
types_fungal = collections.Counter(r["interaction_type"] for r in fungal)

ours = list(csv.DictReader(open("interactions.tsv"), delimiter="\t"))
our_fam = {r["sourceTaxonFamilyName"] for r in ours if r["sourceTaxonFamilyName"]}
our_glomero = sum(r["sourceTaxonPhylumName"] == "Glomeromycota" for r in ours)

out = {
    "query_date": datetime.date.today().isoformat(),
    "globi_records": len(existing),
    "globi_records_georeferenced": sum(r["latitude"] is not None for r in existing),
    "globi_records_fungal": len(fungal),
    "globi_fungal_interaction_types": dict(types_fungal),
    "globi_records_by_source": dict(by_source.most_common()),
    "globi_fungal_records_by_source": dict(by_source_fungal.most_common()),
    "globi_fungal_families": len(ex_fam),
    "this_dataset_records": len(ours),
    "this_dataset_families": len(our_fam),
    "this_dataset_glomeromycota_records": our_glomero,
    "families_new_to_globi_for_host": len(our_fam - ex_fam),
    "families_shared": sorted(our_fam & ex_fam),
    "globi_families_not_in_this_dataset": sorted(ex_fam - our_fam),
}
json.dump(out, open("summary/globi_comparison.json", "w"), indent=2)
print(json.dumps({k: v for k, v in out.items() if "families_" not in k or "new" in k}, indent=2))
print("shared:", len(out["families_shared"]), " globi-only:", len(out["globi_families_not_in_this_dataset"]))
