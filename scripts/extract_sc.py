"""Parse fixed-layout SC-Database reports without merging experimental conditions."""
import collections
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import re
import subprocess

from sc_rules import classify, environment, main_row
from sc_sources import PDF, ROOT, verify

OUT = ROOT / "datasets" / "sc_database"
BLOCK = re.compile(r"Experiment list contains (\d+) experiments for")
REF = re.compile(r"\s+(\d{4}[A-Za-z]+)\s+\((\d+)\)\s*(\d+)\s*$")
META = re.compile(
    r"^(\S+(?: (?:4|IV)\))?)\s+"
    r"(?:(gl|sp|EMF|ISE|sol|vlt|dis|cal|con|oth|ix|kin|nmr)\s+)?"
    r"(?:(NaClO4|NaNO3|NaCl|KCl|KNO3|none|mixed|oth/un|R4N\.X|non-aq|alc/w|diox/w)\s+)?"
    r"(.*?)\s+([CUMA])(?:\s+(.*))?$"
)
HEADER = re.compile(r"^(\S+(?: [;+en](?=\s+L\s))?)\s+(?:(H[\dn]*L|L|HHL|10L|15L)\s+)?(.*?)\s*\((\d+)\)\s*$")
# Require a separate label, so *K1, K2.K3 or DH(K1) cannot become simple K1/K3.
CONST = re.compile(
    r"(?<![^\s,;])(?P<label>\*?[KB](?:\d+|so)?(?:eff|out|in)?"
    r"(?:\((?:[^()]|\([^()]*\))*\))?(?:eff)?)"
    r"\s*(?P<op>=\s*(?:[<>]=?|ca\.|[?~≤≥≈])?|[<>≤≥])\s*"
    r"(?P<value>[-+]?(?:\d+(?:\.\d+)?|\.\d+))(?P<suffix>\s*\?)?"
)
TABLE = re.compile(r"^ {30,}(?:\*?[KB]|E0)")
REVIEW_SOLVENT = re.compile(
    r"\b(?:non[- ]?aqueous|mixed solvents?|propanol|butanol|isopropanol|THF|"
    r"D2O|Me2SO|tetrahydrofuran|ethyl alcohol|methyl alcohol|glycol|alcohol|formamide|"
    r"ethylene carbonate|propylene carbonate|pyridine as solvent|molten)\b", re.I
)


def read_pdf(row):
    text = subprocess.check_output(["pdftotext", "-layout", str(PDF / row["file"]), "-"],
                                   encoding="utf-8")
    return text.rstrip("\f").split("\f")


def metal_name(ion):
    # The source uses repeated + signs for charge but Roman numerals for oxidation state.
    base = ion.rstrip("+")
    charge = len(ion) - len(base)
    if not charge:
        return ion
    if base[-1].isdigit() or base == "VO":
        return f"{base}({charge}+)"
    return base + (str(charge) if charge > 1 else "") + "+"


def ligand(lines, start):
    while not lines[start][1].strip():
        start += 1
    raw = lines[start][1]
    match = HEADER.fullmatch(raw)
    assert match, raw
    formula, parent, name, lid = match.groups()
    desc = []
    for j in range(start+1, len(lines)):
        line = lines[j][1]
        if line.startswith("----------"):
            break
        if line.strip():
            desc.append(line.strip())
    description = " ".join(desc)
    cas = re.search(r"\bCAS\s+(\d+-\d+-\d+)\b", name)
    short = re.sub(r"\s*CAS\s+\d+-\d+-\d+", "", name).strip()
    return dict(formula=formula, parent=parent or "not_reported",
                ligand_name=short or description.split(";")[0].strip(),
                cas=cas[1] if cas else "", ligand_id=lid, ligand_description=description,
                ligand_header=raw, ligand_page=lines[start][0])


def conditions(raw):
    parts = raw.split(maxsplit=1)
    if len(parts) == 2:
        return parts
    if re.fullmatch(r"[.\d]+[Mm%]?|dil|sat|->0", raw):
        return "", raw
    return raw, ""


# For unspecified media, only accept a named 1:1 supporting electrolyte.
SALT = re.compile(
    r"\b(?:(?:Medium|Media)\s*:|Background salt is)\s*"
    r"(?:(?P<conc>[\d.]+)\s*M\s+)?"
    r"(?P<salt>(?:Na|Li|K|Cs|NH4|Me4N|Et4N|NMe4|NEt4|\(CH3\)4N|H)"
    r"(?:ClO4|Cl|Br|NO3|I))(?=\s*(?:$|\.(?:\s|$)|,\s*pH))", re.I
)


def species(e):
    if e["metal"] == "Ta" and "Metal: Ta(V)" in e["notes"]:
        return "Ta(V)"
    if e["metal"] == "Os" and "Os = OsO4(OH)2" in e["notes"]:
        return "OsO4(OH)2"
    return metal_name(e["metal"])


def select(e):
    if e["category"] == "nonmetal":
        return "exclude", "nonmetal", ""
    if not e["ligand_name"]:
        return "review", "missing_ligand_name", ""
    if "not" in e["metal"].lower() or species(e) in {"Os", "Ta", "Tc"}:
        return "review", "metal_state_unspecified", ""
    if "(0)" in e["metal"]:
        return "exclude", "zero_oxidation_state", ""
    conc = e["concentration"]
    result = environment(e | {"concentration": "0"+conc if conc.startswith(".") else conc})
    if (e["medium"] in {"oth/un", "R4N.X"} and
            (result[0] == "include" or result[1] == "aqueous_medium_not_confirmed")):
        salt = SALT.search(e["notes"])
        if not salt:
            return "review", "aqueous_medium_not_confirmed", ""
        if salt["conc"] and float(salt["conc"]) != float(conc.rstrip("Mm")):
            return "review", "conflicting_salt_concentration", ""
        result = ("include", "", "1_to_1_supporting_electrolyte_in_notes: "+salt["salt"])
    if result[0] == "include":
        if re.search(r"error in abstract|only approximate|doubtful|not reliable", e["notes"], re.I):
            return "review", "source_quality_warning", ""
        if REVIEW_SOLVENT.search(e["notes"]):
            return "review", "check_solvent_in_notes", ""
        if e["medium"] == "mixed":
            return "review", "check_mixed_medium", ""
    return result


def constants(table):
    for page, line in table:
        for m in CONST.finditer(line):
            # Preserve inequalities and reject uncertain values, ranges or truncated decimals.
            tail = line[m.end():].strip()
            qualifier = m["op"].lstrip("=").strip() or (m["suffix"] or "").strip()
            if tail and not re.match(r"^[,;]?\s*\*?[KB]", tail):
                qualifier = qualifier or "check_suffix"
            yield dict(label=m["label"], qualifier=qualifier, logk=m["value"],
                       constant_page=page, source_constant_text=m[0])


def parse_report(row, pages):
    lines = [(p, line) for p, page in enumerate(pages, 1) for line in page.splitlines()]
    pdf = row["file"]
    blocks = [(i, int(m[1])) for i, (_, line) in enumerate(lines) if (m := BLOCK.match(line))]
    assert blocks, pdf
    for section, (begin, expected) in enumerate(blocks, 1):
        end = next(i for i in range(begin, len(lines)) if lines[i][1].strip() == "REFERENCES")
        current = None
        starts = []
        for i in range(begin, end):
            page, line = lines[i]
            if line.startswith("**********"):
                current = ligand(lines, i+1)
            ref = REF.search(line)
            if ref:
                assert current and int(ref[3]) == len(starts)+1, (pdf, section, line)
                starts.append((i, current, ref))
        assert len(starts) == expected, (pdf, section, expected, len(starts))
        for k, (i, lig, ref) in enumerate(starts):
            page, raw = lines[i]
            meta = META.fullmatch(raw[:ref.start()])
            assert meta, raw
            ion, method, medium, conditions_text, cal, values = meta.groups()
            assert ion.startswith(pdf[:-4]), (pdf, ion)
            temp, conc = conditions(conditions_text.strip())
            values = values or ""
            first = re.search(r"\*?[KB]|E0", values)
            split = first.start() if first else len(values)
            table = [(page, values[split:])] if first else []
            notes = []
            stop = starts[k+1][0] if k+1 < len(starts) else end
            for p, line in lines[i+1:stop]:
                if line.startswith("**********"):
                    break
                if TABLE.match(line):
                    table.append((p, line.strip()))
                elif line.strip() and not line.startswith(("----------", "Metal ")):
                    notes.append(line.strip())
            e = dict(pdf=pdf, section=section, experiment_no=ref[3], record_id=ref[2],
                     reference=ref[1], page=page, category=row["category"], metal=ion,
                     method=method or "", medium=medium or "", temperature=temp,
                     concentration=conc, cal=cal, flags=values[:split].strip(), **lig,
                     notes=" ".join(notes), raw_table=" | ".join(v for _, v in table),
                     source_row=raw)
            e["status"], e["reason"], e["aqueous_basis"] = select(e)
            # Preserve even unrecognized notation and its individual page for review.
            e["table_pages"] = " | ".join(str(p) for p, _ in table)
            e["unparsed_fragments"] = " | ".join(
                rest for _, t in table if (rest := CONST.sub("", t).strip(" ,;")))
            yield e, list(constants(table))


def classify_constant(e, c, duplicates):
    if e["status"] != "include":
        return None, e["reason"]
    if c["qualifier"]:
        return None, "qualified_or_ambiguous_value"
    if c["label"] in duplicates:
        return None, "repeated_label_in_experiment"
    label = c["label"]
    if re.fullmatch(r"[KB]0\d*", label):
        return None, "nonstandard_index"
    symbol = e["metal"].rstrip("+").split("(")[0]
    cl = classify(label, symbol)
    if not cl:
        return None, "not_unambiguous_binary_formation"
    return cl, ""


def write(name, rows, fields=None):
    with (OUT/name).open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields or list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def extract():
    sources = verify()
    (OUT/"by_element").mkdir(exist_ok=True, parents=True)
    audit, deferred, main, extra, summary = [], [], [], [], []
    with ThreadPoolExecutor(max_workers=4) as pool:
        for src, pages in zip(sources, pool.map(read_pdf, sources)):
            selected = []
            start = len(audit)
            before = len(deferred)
            for e, values in parse_report(src, pages):
                counts = collections.Counter(c["label"] for c in values)
                duplicates = {k for k, v in counts.items() if v > 1}
                included = 0
                for index, c in enumerate(values, 1):
                    cl, reason = classify_constant(e, c, duplicates)
                    if not cl:
                        deferred.append({k: e[k] for k in ("pdf", "section", "experiment_no",
                            "record_id", "metal", "ligand_id", "ligand_name", "status")} |
                            dict(constant_no=index, **c, constant_exclusion_reason=reason))
                        continue
                    r = main_row(e, c, cl, species(e))
                    if e["concentration"].endswith("m"):
                        r["ionic_strength_unit"] = "mol/kg (source m)"
                    r.update(element=e["pdf"][:-4], source_metal=e["metal"], section=e["section"],
                             constant_no=index, experiment_page=e["page"], ligand_page=e["ligand_page"])
                    selected.append(r)
                    included += 1
                audit.append(e | dict(parsed_constants=len(values), selected_constants=included))
            (main if src["category"] == "metal" else extra).extend(selected)
            group = audit[start:]
            summary.append(dict(pdf=src["file"], category=src["category"], pages=len(pages),
                                sections=group[-1]["section"], experiments=len(group),
                                source_species=" | ".join(sorted({e["metal"] for e in group})),
                                selected=len(selected), K1=sum(r["constant_label"]=="K1" for r in selected),
                                deferred=len(deferred)-before,
                                no_parsed_constant=sum(not e["parsed_constants"] for e in group),
                                known_export_limit=src["known_export_limit"]))
    elements = collections.defaultdict(list)
    for r in main + extra:
        elements[r["element"]].append(r)
    for src in sources:
        if src["category"] != "nonmetal":
            symbol = src["file"][:-4]
            write(f"by_element/{symbol}.csv", elements[symbol], list(main[0]))
    write("metals_aqueous_I_le_1.csv", main)
    write("metals_K1_only.csv", [r for r in main if r["constant_label"]=="K1"])
    write("metalloids_aqueous_I_le_1.csv", extra)
    write("experiment_audit.csv", audit)
    write("excluded_or_review_constants.csv", deferred)
    write("coverage.csv", summary)
    stats = dict(reports=len(sources), sections=sum(r["sections"] for r in summary),
                 experiments=len(audit), metals=len(main), metalloids=len(extra),
                 pdf_categories=collections.Counter(r["category"] for r in summary),
                 experiments_by_category=collections.Counter(r["category"] for r in audit),
                 metal_elements_with_data=len({r["element"] for r in main}),
                 metal_species=len({r["metal_ion"] for r in main}),
                 experiments_with_unparsed_fragments=sum(bool(e["unparsed_fragments"]) for e in audit),
                 experiments_with_no_parsed_constant=sum(e["parsed_constants"]==0 for e in audit),
                 metal_K1=sum(r["constant_label"]=="K1" for r in main),
                 metal_ligands=len({r["ligand_database_id"] for r in main}),
                 by_ion=collections.Counter(r["metal_ion"] for r in main),
                 by_type=collections.Counter(r["constant_type"] for r in main),
                 deferred=len(deferred), reasons=collections.Counter(r["constant_exclusion_reason"] for r in deferred))
    (OUT/"summary.json").write_text(json.dumps(stats, indent=2, sort_keys=True)+"\n")
    print(len(audit), "experiments,", len(main), "selected metal constants")


if __name__ == "__main__":
    extract()
