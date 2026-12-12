"""Check source pages, sequence resets, CSV partitions and accepted rows."""
import csv
import json
import re
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor

from extract_sc import OUT, read_pdf
from sc_sources import verify


def read(name):
    with (OUT / name).open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f)


def key(r):
    return r.get("source_pdf") or r["pdf"], r["section"], r["experiment_no"]


def check_pages(pages, audit):
    counts = {}
    for pdf, report in pages.items():
        blocks = re.findall(r"Experiment list contains (\d+) experiments", "\n".join(report))
        counts[pdf] = list(map(int, blocks))
        for section, n in enumerate(counts[pdf], 1):
            for i in range(1, n+1):
                k = (pdf, str(section), str(i))
                e = audit[k]
                line = e["source_row"]
                assert line in report[int(e["page"])-1].splitlines(), k
                assert line.startswith(e["metal"]+" "), k
                assert re.search(r"\s"+e["reference"]+r"\s+\("+e["record_id"]+r"\)\s*"+str(i)+r"$", line), k
                assert e["ligand_header"] in report[int(e["ligand_page"])-1].splitlines(), k
                assert e["ligand_header"].rstrip().endswith("("+e["ligand_id"]+")"), k
                if e["raw_table"]:
                    for p, t in zip(e["table_pages"].split(" | "), e["raw_table"].split(" | "), strict=True):
                        assert t in report[int(p)-1], (k, p, t)
    assert sum(map(sum, counts.values())) == len(audit) == 78392
    return counts


def validate():
    sources = verify()
    with ThreadPoolExecutor(max_workers=4) as pool:
        pages = {s["file"]: p for s, p in zip(sources, pool.map(read_pdf, sources))}
    audit = {}
    for e in read("experiment_audit.csv"):
        k = key(e)
        assert k not in audit
        audit[k] = e
    counts = check_pages(pages, audit)
    by_pdf = defaultdict(list)
    seen = set()
    selected = Counter()
    deferred = Counter()
    labels = {}
    for category in ["metals", "metalloids", "excluded_or_review_constants"]:
        accepted = category != "excluded_or_review_constants"
        for r in read(category+("_aqueous_I_le_1.csv" if accepted else ".csv")):
            k = key(r)
            e = audit[k]
            uid = k + (int(r["constant_no"]),)
            assert uid not in seen and 1 <= uid[-1] <= int(e["parsed_constants"]), uid
            seen.add(uid)
            p = int(r.get("pdf_page") or r["constant_page"])
            raw = r["source_constant_text"]
            assert raw in pages[k[0]][p-1] and raw in e["raw_table"], uid
            if not accepted:
                assert r["constant_exclusion_reason"] and r["record_id"] == e["record_id"]
                deferred[k[0]] += 1
                continue
            assert e["status"] == "include" and e["category"]+"s" == category
            assert r["element"]+".pdf" == k[0] and r["source_metal"] == e["metal"]
            assert r["ligand_name"] == e["ligand_name"] and r["ligand_name"]
            assert r["ligand_database_id"] == e["ligand_id"] and r["chemical_formula"] == e["formula"]
            assert r["database_record_id"] == e["record_id"] and r["reference_code"] == e["reference"]
            assert r["temperature"] == e["temperature"] and r["medium"] == e["medium"]
            assert r["medium"] in {"NaClO4","NaCl","NaNO3","KCl","KNO3","none","oth/un","R4N.X"}
            assert 0 <= float(r["ionic_strength"]) == float(e["concentration"].rstrip("Mm")) <= 1
            assert r["aqueous_evidence"] and r["protonation_state"]
            assert r["constant_label"].startswith(("K","B")) and "Kso" not in r["constant_label"]
            assert re.sub(r"\s", "", raw) == r["constant_label"]+"="+r["logk"], uid
            if r["cas"]:
                digits = r["cas"].replace("-", "")
                assert sum(i*int(d) for i,d in enumerate(digits[-2::-1],1))%10 == int(digits[-1])
            name = k + (r["constant_label"],)
            assert name not in labels, name
            labels[name] = r["logk"]
            by_pdf[k[0]].append(r)
            selected[k] += 1
    assert len(seen) == sum(int(e["parsed_constants"]) for e in audit.values())
    assert all(selected[k] == int(e["selected_constants"]) for k,e in audit.items())
    coverage = list(read("coverage.csv"))
    assert [r["pdf"] for r in coverage] == [s["file"] for s in sources]
    k1 = []
    for r in coverage:
        pdf = r["pdf"]
        assert sum(counts[pdf]) == int(r["experiments"]) and len(pages[pdf]) == int(r["pages"])
        assert int(r["selected"]) == len(by_pdf[pdf]) and int(r["deferred"]) == deferred[pdf]
        if r["category"] != "nonmetal":
            assert list(read("by_element/"+pdf[:-4]+".csv")) == by_pdf[pdf], pdf
        if r["category"] == "metal":
            k1.extend(x for x in by_pdf[pdf] if x["constant_label"] == "K1")
    assert list(read("metals_K1_only.csv")) == k1
    checks = [
        ("Cu.pdf","1","10","K3","1.22"), ("Cu.pdf","1","12","K1","3.53"),
        ("Cu.pdf","1","12","B2","5.86"), ("Cu.pdf","1","12","B3","6.43"),
        ("Cu.pdf","2","1001","K1","8.15"), ("Co.pdf","2","1000","B2","10.18"),
        ("Zn.pdf","1","4999","K1","13.53"), ("Zn.pdf","1","4999","K(Zn+HL)","9.19"),
        ("Lu.pdf","1","4","K1","6.03"), ("Yb.pdf","1","10","K(Yb+HCO3=YbHCO3)","1.48"),
        ("Yb.pdf","1","181","B2","7.3"), ("Md.pdf","1","2","K1","19.7"),
    ]
    for *k, v in checks:
        assert labels[tuple(k)] == v, k
    assert ("Lu.pdf","1","187","K1") not in labels  # t-butanol
    assert ("Fm.pdf","1","3","K1") not in labels  # starred hydrolysis
    stats = json.loads((OUT/"summary.json").read_text())
    assert stats["metal_K1"] == len(k1)
    assert stats["deferred"] == sum(deferred.values())
    assert stats["metals"] + stats["metalloids"] == len(labels)
    result = dict(status="PASS", sha256_verified_pdfs=len(pages), pages=sum(map(len,pages.values())),
                  sections=sum(map(len, counts.values())), experiment_rows_checked=len(audit),
                  parsed_constants_checked=len(seen), selected_metals_and_metalloids_checked=len(labels),
                  deferred_checked=sum(deferred.values()), known_value_checks=len(checks),
                  excluded_value_checks=2, split_and_K1_tables_match=True, unique_selected_keys=True,
                  nonblank_CAS_checksums_pass=True)
    (OUT/"validation.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    validate()
