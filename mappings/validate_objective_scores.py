#!/usr/bin/env python3
"""
Audit of the stored Optuna objective values (CPU-optimised VSEARCH workflow).

For every finite trial in <results_dir>/<barcode>/VSEARCH/optuna_trials.json the script
recomputes, from the files kept for that trial, the terms of the objective that do not
depend on BLAST (P_ambiguity, P_singleton, P_diversity, P_structure) and obtains the
BLAST term by difference:

    P_BLAST(implied) = stored_score - (P_ambiguity + P_singleton + P_diversity + P_structure)

The stored score is consistent with the objective described in the manuscript if the
implied BLAST term lies in [0, 2*ln(101)] (about 9.23), the bounds of
ln(1+(100-identity)) + ln(1+(100-coverage)).

Formulae (as described in the manuscript)
  P_ambiguity = mean % of N over the polished consensus sequences
  P_singleton = 100 * singleton clusters / clusters           (clusters = 'C' records of the .uc file)
  P_diversity = 50 * (1 - H / Hmax), H = Shannon entropy (natural log) of cluster sizes, Hmax = ln(n clusters)
  P_structure = 200 if fewer than 3 clusters contain more than one sequence, otherwise 0

Usage:  python validate_objective_scores.py --results_dir results/CPU --out validation.csv
Files needed per trial N: clusters_trialN.uc and polished_trialN.fasta
(for the best trial, polished_best.fasta is used when polished_trialN.fasta was renamed).
"""
import argparse, csv, json, math, os, re

def uc_sizes(path):
    with open(path) as f:
        return [int(l.split('\t')[2]) for l in f if l.startswith('C')]

def mean_n_percent(path):
    seqs, cur = [], []
    with open(path) as f:
        for l in f:
            if l.startswith('>'):
                if cur: seqs.append(''.join(cur)); cur = []
            else:
                cur.append(l.strip().upper())
    if cur: seqs.append(''.join(cur))
    seqs = [s for s in seqs if s]
    return sum(s.count('N') / len(s) * 100 for s in seqs) / len(seqs) if seqs else 0.0

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--results_dir', required=True)
    ap.add_argument('--out', default='validation.csv')
    a = ap.parse_args()
    upper = 2 * math.log(101)
    rows = []
    for bc in sorted(os.listdir(a.results_dir)):
        vdir = os.path.join(a.results_dir, bc, 'VSEARCH')
        jf = os.path.join(vdir, 'optuna_trials.json')
        if not os.path.exists(jf): continue
        trials = json.load(open(jf))
        finite = [t for t in trials if math.isfinite(t['value'])]
        best = min(finite, key=lambda t: t['value'])['trial'] if finite else None
        for t in finite:
            n = t['trial']
            uc = os.path.join(vdir, f'clusters_trial{n}.uc')
            pf = os.path.join(vdir, f'polished_trial{n}.fasta')
            if not os.path.exists(pf) and n == best:
                pf = os.path.join(vdir, 'polished_best.fasta')
            if not (os.path.exists(uc) and os.path.exists(pf)):
                rows.append([bc, n, t['value'], '', '', '', '', '', 'files_missing']); continue
            sz = uc_sizes(uc); tc = len(sz); tot = sum(sz)
            H = -sum(s / tot * math.log(s / tot) for s in sz)
            p_div = 50 * (1 - H / math.log(tc)) if tc > 1 else 50.0
            p_sing = 100 * sum(1 for s in sz if s == 1) / tc
            p_amb = mean_n_percent(pf)
            p_str = 200 if sum(1 for s in sz if s > 1) < 3 else 0
            blast = t['value'] - (p_amb + p_sing + p_div + p_str)
            status = 'ok' if 0 <= blast <= upper else 'OUT_OF_RANGE'
            rows.append([bc, n, round(t['value'], 3), round(p_amb, 3), round(p_sing, 3), round(p_div, 3), p_str, round(blast, 3), status])
    with open(a.out, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['barcode', 'trial', 'stored_score', 'P_ambiguity', 'P_singleton', 'P_diversity', 'P_structure', 'P_BLAST_implied', 'status'])
        w.writerows(rows)
    chk = [r for r in rows if r[-1] != 'files_missing']
    print(f'finite trials: {len(rows)} | checked: {len(chk)} | in range: {sum(r[-1]=="ok" for r in chk)} | out of range: {sum(r[-1]=="OUT_OF_RANGE" for r in chk)}')

if __name__ == '__main__':
    main()
