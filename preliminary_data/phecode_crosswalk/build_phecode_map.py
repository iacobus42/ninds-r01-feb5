"""
Build a complete ICD-10-CM -> phecode 1.2 map for claims data.

  Base map   Phecode::Phecode_map (vcastro/Phecode, release of Aug 2026 or later), the official
             combined phecode 1.2 file. It runs through the October 2017 codes.
  Fill       Codes the base map leaves out, taken from PheWAS::phecode_map (mostly codes with an X
             placeholder such as H81.8X1, and codes retired in October 2016).
  New codes  CMS ICD-10-CM conversion table: each later code is traced back to the code(s) it
             replaced until one is in the base map.
  Parents    Added last, for every code: 331.1 also gives 331 (the rule the Phecode package uses).

How each new code is mapped, in order
  official        already in the base or fill map (nothing inferred)
  reviewed        set by hand in REVIEWED below
  chain           traced back through the CMS table
  category        the CMS table points to a different 3-character category and the code's own
                  neighbors map elsewhere (C81.0A lymphoma in remission -> Z85.71 history): uses
                  the neighbors. Injury and external-cause codes keep the traced answer.
  neighbors       CMS gives no usable old code: uses the nearest code(s) in the same category
  unresolved      left unmapped

Usage: python3 build_phecode_map.py <cms_conversion_table.csv> <Phecode package data folder>
                                    <PheWAS package data folder> <output folder>
"""
import os, re, sys
import pandas as pd
import pyreadr

# Hand decisions: dotless code prefix -> phecodes ([] = leave unmapped). Longest prefix wins.
REVIEWED = {
    "F32A":   ["296.2"],   # depression, unspecified: ICD-9 311 is 296.2, not major depression
    "F109":   ["317"],     # alcohol use, unspecified: CMS lists Z72.89 (lifestyle problem)
    "I5A":    ["414"],     # as I51.89; non-ischemic myocardial injury: CMS lists a myocardial infarction code
    "K5283":  ["558"],     # microscopic colitis: same as K52.831 and K52.832 in the base map
    "K553":   ["569"],     # necrotizing enterocolitis: CMS lists chronic vascular disease of intestine
    "N612":   ["613.1"],   # breast abscess: CMS leads to carbuncle and furuncle
    "Z9889":  [],          # other postprocedural states: only neighbor is bariatric surgery
}

# Optional changes to codes the published map already has. Empty on purpose: published mappings are
# kept exactly as they are, and this script only adds codes the published map does not have.
# Example: {"K5904": ["563"]} would move chronic idiopathic constipation out of 560.2 (impaction).
BASE_FIXES = {}

nodot = lambda s: s.upper().replace(".", "")


# ------------------------------------------------------------------ phecode hierarchy
def is_parent(q, p):
    """True if phecode q is an ancestor of p: 331 of 331.1, 250.2 of 250.22 (never 100 of 1001)."""
    return q != p and p.startswith(q + ("" if "." in q else "."))


def most_specific(ph):
    return frozenset(p for p in ph if not any(is_parent(p, q) for q in ph))


class Hierarchy:
    def __init__(self, valid):
        self.valid = set(valid)
        self.up = {p: {p} | {q for q in self._cuts(p) if q in self.valid} for p in self.valid}

    @staticmethod
    def _cuts(p):
        root, _, dec = p.partition(".")
        return [root] + [f"{root}.{dec[:i]}" for i in range(1, len(dec))] if dec else []

    def expand(self, ph):
        return frozenset().union(*(self.up[p] for p in ph)) if ph else frozenset()

    def shared(self, sets):
        """Most specific phecodes that every set has, counting parents; empty if none."""
        sets = [self.expand(s) for s in sets if s]
        return most_specific(frozenset.intersection(*sets)) if sets else frozenset()


# ------------------------------------------------------------------ CMS table
CODE = r"[A-Z][0-9A-Z][0-9A-Z]\.?[0-9A-Z]{0,4}"


def parse_old(raw):
    """-> (groups, note). Groups are joined by 'and' (all apply); tokens inside one are alternatives."""
    s = re.sub(r"\s+", " ", raw).strip()
    if not s or s.lower() == "none":
        return [], ""
    note = ""
    m = re.search(r"\s+AND Code from categories (\S+)", s)       # 'use additional code' clause
    if m:
        s, note = s[:m.start()], f"ignored additional-code clause {m.group(1)}"
    s = re.sub(r"(?i)\b(codes? in categories|a code from)\s+", "", s)
    s = re.sub(r"(?<=[0-9A-Z])\s*-\s*(?=[A-Z][0-9])", "-", s)
    # a list with commas or semicolons offers alternatives; a plain 'and' / '&' combines codes
    seps = r"\s*[,;]\s*|\s+(?:and|AND|&)\s+"
    pieces = [[t for t in re.split(seps, s)]] if re.search(r"[,;]", s) else [[t] for t in re.split(r"\s+(?:and|AND|&)\s+", s)]
    groups = []
    for piece in pieces:
        g = []
        for t in piece:
            if re.fullmatch(CODE, t):
                g.append(("code", nodot(t)))
            elif re.fullmatch(rf"{CODE}-{CODE}", t):
                g.append(("range", tuple(nodot(x) for x in t.split("-"))))
            elif re.fullmatch(r"[A-Z][0-9A-Z.]{2,8}-", t):
                g.append(("prefix", nodot(t[:-1])))
            else:
                note = "; ".join(x for x in (note, f"could not read '{t}'") if x)
        if g:
            groups.append(g)
    return groups, note


def fiscal_year(s):
    if re.fullmatch(r"\d{4}", s):
        return int(s) + 1                          # year-only rows start October 1 of that year
    mm, dd, yy = s.split("/")
    return 2000 + int(yy)                          # January / April releases fall in that fiscal year


def read_cms(path):
    c = pd.read_csv(path, encoding="utf-8-sig", dtype=str, keep_default_na=False)
    c.columns = [x.strip() for x in c.columns]
    c = c.apply(lambda x: x.str.strip())
    c["k"] = c.new_code.map(nodot)
    c["fy"] = c.start_year.map(fiscal_year)
    c = c.drop_duplicates(["k", "old_code"])
    parsed = c.old_code.map(parse_old)
    c["groups"], c["note"] = parsed.str[0], parsed.str[1]
    return c


# ------------------------------------------------------------------ resolution
class Resolver:
    def __init__(self, base, links, hier):
        self.base, self.links, self.h = base, links, hier
        self.by3 = {}
        for k in sorted(base):
            self.by3.setdefault(k[:3], []).append(k)
        self.keys = sorted(base)

    def under(self, pfx):
        pool = self.by3.get(pfx[:3], []) if len(pfx) >= 3 else self.keys
        return [k for k in pool if k.startswith(pfx)]

    def in_range(self, a, b, seventh):
        ks = [k for k in self.keys if k[:len(a)] >= a and k[:len(b)] <= b]
        if len(a) == 7 and len(b) == 7:            # keep to the same encounter character (A, D, S...)
            ks = [k for k in ks if len(k) == 7 and k[6] == seventh] or ks
        return ks

    def token(self, tok, seventh, seen):
        """-> (phecodes, path) for one old code, range or wildcard."""
        kind, v = tok
        if kind == "code":
            if v in self.base:
                return self.base[v], [v]
            if v in self.links and v not in seen:
                ph, path = self.chain(v, seen | {v})
                if ph:
                    return ph, [v] + path
            return self.h.shared([self.base[k] for k in self.under(v)]), [v + "*"]
        ks = self.in_range(*v, seventh) if kind == "range" else self.under(v)
        return self.h.shared([self.base[k] for k in ks]), ["-".join(v) if kind == "range" else v + "*"]

    def chain(self, code, seen=frozenset()):
        out, paths = frozenset(), []
        for group in self.links.get(code, []):
            res = [self.token(t, code[-1], seen | {code}) for t in group]
            got = [ph for ph, _ in res if ph]
            ph = self.h.shared(got) if got else frozenset()
            if ph:
                out |= ph
                paths.append(" / ".join(" < ".join(p) for q, p in res if q))
        return most_specific(out), paths

    def neighbors(self, code):
        """Nearest code(s) already mapped in the same 3-character category."""
        for n in range(len(code) - 1, 2, -1):
            p = code[:n]
            if p in self.base:
                return self.base[p], p
            sib = self.under(p)
            if len(code) == 7 and code[0] in "STM":  # injuries: compare like encounters with like
                sib = [k for k in sib if len(k) == 7 and k[6] == code[6]] or sib
            if sib:
                return self.h.shared([self.base[k] for k in sib]), p + "*"
        return frozenset(), ""


def agree(a, b):
    """Same top-level phecode in common."""
    top = lambda s: {p.split(".")[0] for p in s}
    return bool(top(a) & top(b))


def load_base(data_dir, phewas_dir=None):
    if not os.path.exists(os.path.join(data_dir, "Phecode_map_unrolled.rda")):
        sys.exit("This Phecode package data folder is older than August 2026. Older releases carry mapping "
                 "errors (e.g. Z73 -> hearing loss). Update: remotes::install_github('vcastro/Phecode')")
    rd = lambda n: list(pyreadr.read_r(os.path.join(data_dir, n)).values())[0]
    m, d = rd("Phecode_map.rda"), rd("Phecode_definitions.rda")
    m = m[(m.vocabulary_id == "ICD10CM") & ~m.code.str.contains("-")].assign(k=lambda x: x.code.map(nodot))
    hier = Hierarchy(set(d.phecode) | set(m.phecode))
    base = m.groupby("k").phecode.apply(lambda s: most_specific(frozenset(s))).to_dict()
    src = dict.fromkeys(base, "phecode_1.2")
    if phewas_dir:
        w = rd(os.path.join(os.path.abspath(phewas_dir), "phecode_map.rda"))
        w = w[(w.vocabulary_id == "ICD10CM") & ~w.code.str.contains("-")].assign(k=lambda x: x.code.map(nodot))
        fill = w[~w.k.isin(list(base)) & w.phecode.isin(hier.valid)].groupby("k").phecode.apply(lambda s: most_specific(frozenset(s)))
        base.update(fill.to_dict())
        src.update(dict.fromkeys(fill.index, "phewas_fill"))
    base.update({k: frozenset(v) for k, v in BASE_FIXES.items()})
    src.update(dict.fromkeys(BASE_FIXES, "corrected"))
    return base, hier, dict(zip(d.phecode, d.phecode_desc)), src


INJURY = set("STVWXY")


def resolve(code, r):
    """-> (method, phecodes, traced, neighbors, path)"""
    traced, path = r.chain(code)
    near = r.neighbors(code)[0] if code[0] not in "VWXY" else frozenset()   # external causes: too mixed
    hit = max((p for p in REVIEWED if code.startswith(p)), key=len, default=None)
    if hit is not None:
        return "reviewed", frozenset(REVIEWED[hit]), traced, near, path
    if traced:
        old3 = {(v if isinstance(v, str) else v[0])[:3] for g in r.links.get(code, []) for _, v in g}
        moved = code[:3] not in old3
        if near and moved and code[0] not in INJURY and not agree(traced, near):
            return "category", near, traced, near, path
        return "chain", traced, traced, near, path
    if near:
        return "neighbors", near, traced, near, path
    return "unresolved", frozenset(), traced, near, path


def main():
    cms_path, phecode_dir, phewas_dir, out = sys.argv[1:5]
    os.makedirs(out, exist_ok=True)
    base, hier, desc, src = load_base(phecode_dir, phewas_dir)
    cms = read_cms(cms_path)
    links = {}
    for k, gs in zip(cms.k, cms.groups):
        links.setdefault(k, []).extend(gs)
    r = Resolver(base, links, hier)
    join = lambda s: ",".join(sorted(s))
    label = lambda s: "; ".join(desc.get(p, "") for p in sorted(s))

    # cleaned CMS table: one row per new code x old code / range / wildcard
    rows = []
    for t in cms.itertuples():
        for i, g in enumerate(t.groups or [[("none", "")]], 1):
            for kind, v in g:
                rows.append((t.new_code, t.k, t.fy, i, kind, v if isinstance(v, str) else "-".join(v), t.old_code, t.note))
    pd.DataFrame(rows, columns=["new_code", "new_dx", "fiscal_year", "part", "old_type", "old_dx", "cms_old_code", "note"]
                 ).to_csv(os.path.join(out, "cms_conversion_clean.csv"), index=False)

    # one row per new code
    new_map, detail = {}, []
    info = cms.drop_duplicates("k").set_index("k")
    for k in info.index:
        if k in base:
            method, ph, traced, near, path = ("corrected" if k in BASE_FIXES else "official"), base[k], base[k], frozenset(), []
        else:
            method, ph, traced, near, path = resolve(k, r)
            if ph:
                new_map[k] = (method, ph)
        detail.append((info.new_code[k], k, info.fy[k], info.old_code[k], method, join(ph), label(ph),
                       join(traced), join(near), " + ".join(path)))
    detail = pd.DataFrame(detail, columns=["new_code", "dx", "fiscal_year", "cms_old_code", "method", "phecode",
                                           "phecode_desc", "traced_phecode", "neighbor_phecode", "path"])
    detail.to_csv(os.path.join(out, "new_codes_detail.csv"), index=False)

    # final map with every parent
    rows = [(k, 10, p, "direct" if p in ph else "parent", src[k]) for k, ph in base.items() for p in hier.expand(ph)]
    rows += [(k, 10, p, "direct" if p in ph else "parent", m) for k, (m, ph) in new_map.items() for p in hier.expand(ph)]
    final = pd.DataFrame(rows, columns=["dx", "icd_version", "phecode", "level", "source"]).sort_values(["dx", "phecode"])
    final.to_csv(os.path.join(out, "phecode_map_icd10cm.csv"), index=False)

    # checks: stop rather than hand over a map with the old problems
    assert not final.duplicated(["dx", "phecode"]).any()
    assert final.dx.str.fullmatch(r"[A-Z0-9]{3,7}").all()
    have = final.groupby("dx").phecode.apply(set)
    for p, up in hier.up.items():
        ks = final.loc[final.phecode == p, "dx"]
        assert all(up <= have[k] for k in ks), f"{p}: a parent is missing"
    for k, want in {"G912": {"331", "331.1"}, "G250": {"333", "333.1"}, "G20A1": {"332"}, "F32A": {"296", "296.2"},
                    "G4733": {"327", "327.3", "327.32"}}.items():
        assert have[k] == want, (k, have[k])

    # published codes must be exactly as published, apart from anything listed in BASE_FIXES
    pub = list(pyreadr.read_r(os.path.join(phecode_dir, "Phecode_map_unrolled.rda")).values())[0]
    pub = pub[(pub.vocabulary_id == "ICD10CM") & ~pub.code.str.contains("-")]
    pub = pub.assign(k=pub.code.map(nodot)).groupby("k").phecode.apply(set)
    moved = [k for k in pub.index if k not in BASE_FIXES and pub[k] != have[k]]
    assert not moved, f"published mappings changed: {moved[:10]}"
    print(f"published codes unchanged: {len(pub) - len(BASE_FIXES):,}; codes added: {final.dx.nunique() - len(pub):,}")

    print(f"final map: {len(final):,} rows, {final.dx.nunique():,} codes, {final.phecode.nunique():,} phecodes")
    print(detail.method.value_counts().to_string())


if __name__ == "__main__":
    main()
