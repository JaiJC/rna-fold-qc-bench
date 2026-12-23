#!/usr/bin/env python3
"""
RNA fold benchmark + scaling + QC-gate study on public Rfam / comparative-structure data.

Question: when you scale an RNA structure program from "run it by hand on a few
sequences" to "run it on everything", (1) where does it stop being accurate,
(2) what does it cost as sequence length grows, and (3) can a cheap, reference-free
QC signal tell you which outputs to trust?

Data (public, shipped in ./data, taken from the Infernal repository, BSD-3):
  Rfam seed alignments with annotated secondary structure: tRNA, 5S rRNA,
  Cobalamin riboswitch, bacterial RNase P, SRP RNA (eukaryotic + plant),
  Vault RNA, snR75 snoRNA, plus SSU rRNA with per-sequence comparative structures.
Ground truth: per-sequence structure if the file has one (#=GR SS), otherwise the
family consensus structure (#=GC SS_cons) projected onto each sequence (pairs kept only
if both columns are residues and form a canonical AU/GC/GU pair; pseudoknots ignored).
This is a proxy for experimental truth, not a replacement for it.

Programs compared (all ViennaRNA 2.x, one library, different parameter sets / outputs):
  turner_mfe, andronescu_mfe, langdon_mfe, turner_mea.
Everything is deterministic (fixed seed, fixed subsample cap). Run: python3 script.py
"""
import os, sys, time, math, random, json
import numpy as np
import RNA

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
CAP = 100            # max sequences per family (deterministic random subsample)
SEED = 7
USD_PER_CORE_HOUR = 0.04   # ASSUMPTION for cost projection, edit to your cloud price
FAMILIES = [
    ("tRNA", "tRNA.sto"), ("5S_rRNA", "5S_rRNA.sto"), ("Cobalamin", "Cobalamin.sto"),
    ("Vault", "Vault.sto"), ("snR75", "snR75.sto"), ("Plant_SRP", "Plant_SRP.sto"),
    ("SRP_euk", "srp-euk.sto"), ("RNaseP_bact", "rnaseP-eubact.sto"), ("SSU_rRNA", "ssu.sto"),
]
OPEN, CLOSE = "<([{", ">)]}"
CANON = {("A","U"),("U","A"),("G","C"),("C","G"),("G","U"),("U","G")}


def parse_sto(path):
    seqs, order, grss, ss_cons = {}, [], {}, ""
    for line in open(path, errors="ignore"):
        line = line.rstrip("\n")
        if not line or line.startswith("//") or line.startswith("# STOCKHOLM"):
            continue
        if line.startswith("#=GC SS_cons"):
            ss_cons += line.split()[-1]
        elif line.startswith("#=GR"):
            p = line.split()
            if len(p) >= 4 and p[2] == "SS":
                grss[p[1]] = grss.get(p[1], "") + p[3]
        elif line.startswith("#"):
            continue
        else:
            p = line.split(None, 1)
            if len(p) == 2:
                if p[0] not in seqs:
                    order.append(p[0]); seqs[p[0]] = ""
                seqs[p[0]] += p[1].strip()
    return seqs, order, grss, ss_cons


def pairs_from_ss(ss):
    st, out = [], []
    for i, c in enumerate(ss):
        if c in OPEN:
            st.append((c, i))
        elif c in CLOSE:
            k = CLOSE.index(c)
            for t in range(len(st) - 1, -1, -1):
                if st[t][0] == OPEN[k]:
                    out.append((st[t][1], i)); del st[t]; break
    return out


def project(aln_seq, aln_ss):
    """Return (ungapped RNA sequence, set of (i,j) pairs in ungapped coordinates)."""
    idx, res = {}, []
    for col, ch in enumerate(aln_seq):
        if ch in "-.":
            continue
        ch = ch.upper().replace("T", "U")
        if ch not in "ACGU":
            ch = "N"
        idx[col] = len(res); res.append(ch)
    seq = "".join(res)
    pairs = set()
    for a, b in pairs_from_ss(aln_ss):
        if a in idx and b in idx and (seq[idx[a]], seq[idx[b]]) in CANON:
            pairs.add((idx[a], idx[b]))
    return seq, pairs


def matched_fraction(ss):
    """Share of bracket characters that form a matched pair (detects inconsistent annotation)."""
    n_br = sum(1 for c in ss if c in OPEN or c in CLOSE)
    return 2 * len(pairs_from_ss(ss)) / n_br if n_br else 0.0


def db_pairs(db):
    return set(pairs_from_ss(db))


def f1(pred, ref):
    if not ref:
        return float("nan")
    tp = len(pred & ref)
    p = tp / len(pred) if pred else 0.0
    r = tp / len(ref)
    return 2 * p * r / (p + r) if (p + r) else 0.0


def load_all():
    rnd = random.Random(SEED)
    items = []
    for fam, fn in FAMILIES:
        seqs, order, grss, ss_cons = parse_sto(os.path.join(DATA, fn))
        cand = []
        for name in order:
            aln = seqs[name]
            ss = grss.get(name) if name in grss else ss_cons
            if not ss or len(ss) != len(aln):
                continue
            if matched_fraction(ss) < 0.9:
                continue
            seq, ref = project(aln, ss)
            if len(seq) < 30 or len(ref) < 5 or seq.count("N") > 0.02 * len(seq):
                continue
            cand.append((fam, name, seq, ref))
        rnd.shuffle(cand)
        items += cand[:CAP]
    return items


def run_program(items, loader, label):
    loader()
    rows = []
    for fam, name, seq, ref in items:
        t0 = time.perf_counter()
        fc = RNA.fold_compound(seq)
        ss, mfe = fc.mfe()
        dt = time.perf_counter() - t0
        rows.append(dict(prog=label, fam=fam, name=name, n=len(seq), t=dt, f1=f1(db_pairs(ss), ref)))
    return rows


def run_turner_ensemble(items):
    RNA.params_load_RNA_Turner2004()
    rows = []
    for fam, name, seq, ref in items:
        t0 = time.perf_counter()
        fc = RNA.fold_compound(seq)
        ss, mfe = fc.mfe()
        t_mfe = time.perf_counter() - t0
        t1 = time.perf_counter()
        fc.exp_params_rescale(mfe)
        fc.pf()
        mea_ss, _ = fc.MEA()
        ed = fc.ensemble_defect(ss)
        p_mfe = fc.pr_structure(ss)
        t_pf = time.perf_counter() - t1
        rows.append(dict(fam=fam, name=name, n=len(seq), t_mfe=t_mfe, t_pf=t_pf,
                         f1_mfe=f1(db_pairs(ss), ref), f1_mea=f1(db_pairs(mea_ss), ref),
                         ed=ed, p_mfe=p_mfe))
    return rows


def spearman(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    rx = np.argsort(np.argsort(x)); ry = np.argsort(np.argsort(y))
    if rx.std() == 0 or ry.std() == 0:
        return float("nan")
    return float(np.corrcoef(rx, ry)[0, 1])


def main():
    out = []
    P = out.append
    items = load_all()
    P("RNA FOLD BENCHMARK, SCALING AND QC-GATE STUDY")
    P("ViennaRNA %s | seed %d | cap %d sequences per family" % (RNA.__version__, SEED, CAP))
    P("sequences evaluated: %d across %d families" % (len(items), len({i[0] for i in items})))
    P("")

    # accuracy by program and family
    progs = {}
    progs["turner_mfe"] = None  # filled from ensemble run (same MFE)
    ens = run_turner_ensemble(items)
    and_rows = run_program(items, RNA.params_load_RNA_Andronescu2007, "andronescu_mfe")
    lan_rows = run_program(items, RNA.params_load_RNA_Langdon2018, "langdon_mfe")
    RNA.params_load_RNA_Turner2004()

    fams = [f for f, _ in FAMILIES]
    P("1) ACCURACY: mean base-pair F1 against reference structure, by family and program")
    P("%-13s %5s %6s | %-10s %-14s %-12s %-10s" % ("family", "n_seq", "med_len", "turner_mfe", "andronescu_mfe", "langdon_mfe", "turner_mea"))
    best_tally = {}
    for fam in fams:
        e = [r for r in ens if r["fam"] == fam]
        a = [r for r in and_rows if r["fam"] == fam]
        l = [r for r in lan_rows if r["fam"] == fam]
        if not e:
            continue
        m = dict(turner_mfe=np.mean([r["f1_mfe"] for r in e]), andronescu_mfe=np.mean([r["f1"] for r in a]),
                 langdon_mfe=np.mean([r["f1"] for r in l]), turner_mea=np.mean([r["f1_mea"] for r in e]))
        best = max(m, key=m.get); best_tally[fam] = best
        P("%-13s %5d %6d | %-10.3f %-14.3f %-12.3f %-10.3f  best=%s" % (
            fam, len(e), int(np.median([r["n"] for r in e])), m["turner_mfe"], m["andronescu_mfe"], m["langdon_mfe"], m["turner_mea"], best))
    P("")
    allm = dict(turner_mfe=np.mean([r["f1_mfe"] for r in ens]), andronescu_mfe=np.mean([r["f1"] for r in and_rows]),
                langdon_mfe=np.mean([r["f1"] for r in lan_rows]), turner_mea=np.mean([r["f1_mea"] for r in ens]))
    P("pooled mean F1 (all sequences): " + ", ".join("%s=%.3f" % kv for kv in allm.items()))
    P("distinct 'best program' across families: %d of %d families -> %s" % (len(set(best_tally.values())), len(best_tally), sorted(set(best_tally.values()))))
    fam_means = {f: np.mean([r["f1_mfe"] for r in ens if r["fam"] == f]) for f in fams if any(r["fam"] == f for r in ens)}
    lo = min(fam_means, key=fam_means.get); hi = max(fam_means, key=fam_means.get)
    P("turner_mfe spread across families: best %s %.3f, worst %s %.3f" % (hi, fam_means[hi], lo, fam_means[lo]))
    P("")

    # cost and scaling
    ns = np.array([r["n"] for r in ens], float)
    tm = np.array([r["t_mfe"] for r in ens], float)
    tp = np.array([r["t_pf"] for r in ens], float)
    sl_m = np.polyfit(np.log(ns), np.log(tm), 1)[0]
    sl_p = np.polyfit(np.log(ns), np.log(tp), 1)[0]
    P("2) COST AND SCALING (single core, this machine)")
    P("log-log slope of runtime vs length: MFE %.2f, partition function + MEA %.2f (ideal dynamic programming = 3)" % (sl_m, sl_p))
    bins = [(0, 100), (100, 200), (200, 400), (400, 800), (800, 3000)]
    P("%-10s %5s %12s %12s %16s" % ("length", "n_seq", "mfe_s/seq", "pf_s/seq", "core-h per 1M seq (mfe+pf)"))
    proj = {}
    for lo_, hi_ in bins:
        sel = (ns >= lo_) & (ns < hi_)
        if sel.sum() == 0:
            continue
        a, b = tm[sel].mean(), tp[sel].mean()
        ch = (a + b) * 1e6 / 3600
        proj[(lo_, hi_)] = ch
        P("%-10s %5d %12.4f %12.4f %16.1f" % ("%d-%d" % (lo_, hi_), sel.sum(), a, b, ch))
    P("assumed price %.2f USD per core-hour (edit USD_PER_CORE_HOUR): 1M sequences of 200-400 nt = about %.0f USD, 800+ nt = about %.0f USD" % (
        USD_PER_CORE_HOUR, proj.get((200, 400), float("nan")) * USD_PER_CORE_HOUR, proj.get((800, 3000), float("nan")) * USD_PER_CORE_HOUR))
    P("")

    # QC gate
    ed = np.array([r["ed"] for r in ens]); f1m = np.array([r["f1_mfe"] for r in ens]); pm = np.array([r["p_mfe"] for r in ens])
    P("3) REFERENCE-FREE QC GATE: can a cheap signal predict which predictions to trust?")
    P("Spearman(ensemble defect, F1) pooled = %.3f ; Spearman(P(MFE structure), F1) pooled = %.3f" % (spearman(ed, f1m), spearman(pm, f1m)))
    within = []
    for fam in fams:
        idx = [i for i, r in enumerate(ens) if r["fam"] == fam]
        if len(idx) >= 20:
            within.append((fam, spearman(ed[idx], f1m[idx])))
    P("within-family Spearman(ensemble defect, F1): " + ", ".join("%s %.2f" % w for w in within))
    def auc_bad(score, f1v, cut=0.4):
        bad = f1v < cut
        if bad.sum() == 0 or (~bad).sum() == 0:
            return float("nan")
        r = np.argsort(np.argsort(score)) + 1.0
        return float((r[bad].sum() - bad.sum() * (bad.sum() + 1) / 2) / (bad.sum() * (~bad).sum()))
    P("AUC of ensemble defect for spotting a poor prediction (F1 < 0.4), pooled: %.3f (0.5 = no signal)" % auc_bad(ed, f1m))
    P("budgeted gate: flag the 30% of predictions with the highest ensemble defect for review or a stronger program")
    P("%-13s %7s %10s %10s %9s" % ("scope", "n", "F1_kept", "F1_flagged", "F1_all"))
    def gate_row(label, mask):
        e, f = ed[mask], f1m[mask]
        if mask.sum() < 20:
            return None
        cut = np.quantile(e, 0.7)
        keep = e <= cut
        P("%-13s %7d %10.3f %10.3f %9.3f" % (label, mask.sum(), f[keep].mean(), f[~keep].mean(), f.mean()))
        return f[keep].mean() - f.mean()
    ups = []
    u = gate_row("ALL pooled", np.ones(len(ed), bool))
    for fam in fams:
        u = gate_row(fam, np.array([r["fam"] == fam for r in ens]))
        if u is not None:
            ups.append((fam, u))
    P("families where the kept 70%% beat the family average: %d of %d; mean uplift %.3f F1" % (
        sum(1 for _, u in ups if u > 0), len(ups), np.mean([u for _, u in ups])))
    P("")
    P("4) READING THIS RESULT")
    P("- Accuracy depends strongly on data type and on the parameter set; no single program wins everywhere.")
    P("- Runtime grows steeply with length, so cost per sequence is set by the length distribution, not the count.")
    P("- Where the ensemble-defect gate separates good from bad predictions, it can route work: accept cheap results,")
    P("  send low-confidence ones to a stronger or slower program or to review, instead of scaling blindly.")
    P("- Caveat: structures are Rfam-style reference annotations, not experimental truth; programs are ViennaRNA variants,")
    P("  used here as a stand-in for the programs a team actually runs. The harness, not the tool, is the deliverable.")
    text = "\n".join(out)
    print(text)
    open(os.path.join(HERE, "result.txt"), "w").write(text + "\n")
    # save plot data for the report (kept outside the project folder by the caller)
    json.dump(dict(
        fams=[f for f in fams if f in fam_means],
        acc={f: [float(np.mean([r["f1_mfe"] for r in ens if r["fam"] == f])),
                 float(np.mean([r["f1"] for r in and_rows if r["fam"] == f])),
                 float(np.mean([r["f1"] for r in lan_rows if r["fam"] == f])),
                 float(np.mean([r["f1_mea"] for r in ens if r["fam"] == f]))] for f in fams if f in fam_means},
        n=ns.tolist(), t_mfe=tm.tolist(), t_pf=tp.tolist(), ed=ed.tolist(), f1=f1m.tolist(),
        fam_of=[r["fam"] for r in ens], slope_m=float(sl_m), slope_p=float(sl_p)),
        open(os.environ.get("PLOT_JSON", "/tmp/plot_data.json"), "w"))


if __name__ == "__main__":
    main()
