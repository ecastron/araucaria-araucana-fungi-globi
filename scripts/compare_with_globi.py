"""Compare this dataset's fungal records with what GloBI already holds for Araucaria araucana.

Queries the GloBI API for interactions with Araucaria araucana as target (source = the partner),
keeps fungal partners and compares fungal families and genera with interactions.tsv.
Run from the repository root:  python3 scripts/compare_with_globi.py
"""
import csv, json, urllib.request, collections, datetime

URL = ("https://api.globalbioticinteractions.org/interaction?targetTaxon=Araucaria%20araucana"
       "&type=json.v2&limit=4096&field=source_taxon_path&field=interaction_type&field=source_taxon_name")
req = urllib.request.Request(URL, headers={"User-Agent": "globi-dataset-check/1.0"})
existing = json.load(urllib.request.urlopen(req))
assert len(existing) < 4096, "raise the limit: the query may be truncated"

fungal = [r for r in existing if " Fungi " in f" {r['source_taxon_path']} "]
ex_fam, ex_gen = set(), set()
for r in fungal:
    parts = [p.strip() for p in r["source_taxon_path"].split("|")]
    ex_fam.update(p for p in parts if p.endswith("aceae"))
    name = r["source_taxon_name"]
    ex_gen.add(name.split()[0])

ours = list(csv.DictReader(open("interactions.tsv"), delimiter="\t"))
our_fam = {r["sourceTaxonFamilyName"] for r in ours if r["sourceTaxonFamilyName"]}
our_gen = {r["sourceTaxonGenusName"] for r in ours if r["sourceTaxonGenusName"]}

types = collections.Counter(r["interaction_type"] for r in existing)
out = {
    "query_date": datetime.date.today().isoformat(),
    "globi_records_all_partners": len(existing),
    "globi_interaction_types": dict(types),
    "globi_records_fungal_partners": len(fungal),
    "globi_fungal_families": len(ex_fam),
    "globi_fungal_genera": len(ex_gen),
    "this_dataset_records": len(ours),
    "this_dataset_families": len(our_fam),
    "this_dataset_genera": len(our_gen),
    "families_new_to_globi_for_host": len(our_fam - ex_fam),
    "genera_new_to_globi_for_host": len(our_gen - ex_gen),
    "families_shared": sorted(our_fam & ex_fam),
}
json.dump(out, open("summary/globi_comparison.json", "w"), indent=2)
print(json.dumps(out, indent=2))
