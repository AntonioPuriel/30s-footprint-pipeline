#!/usr/bin/env python3
"""Final report of the 30s-footprint-pipeline: one self-contained HTML file
(English / French) and a supplementary Excel workbook with every table.

Usage: python3 report/report.py <results dir> [<figures dir>] [<output dir>]
  figures dir: <results dir>/figures by default (written by report/figures.R)
  output dir:  <results dir>/report by default

Writes <output dir>/30s_footprint_report.html (figures, fonts and the workbook
embedded: it opens with a double click, without a server) and
<output dir>/30s_footprint_supplementary.xlsx. Standard library only
(Python >= 3.6). Tables or figures that are missing are left out.
"""

import base64
import csv
import html
import json
import os
import re
import sys
from datetime import date

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from xlsx_writer import Workbook  # noqa: E402
import concepts  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)


# ---------------------------------------------------------------- inputs

def read_tsv(path, header=True):
    if not os.path.isfile(path):
        return None
    with open(path, encoding="utf-8", newline="") as f:
        rows = [r for r in csv.reader(f, delimiter="\t") if r and not r[0].startswith("#")]
    if not header:
        return rows
    return [dict(zip(rows[0], r)) for r in rows[1:]] if rows else []


def num(x, default=None):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def fmt_p(p):
    if p is None:
        return "NA"
    if p < 0.001:
        m, e = ("%.1e" % p).split("e")
        return "%s·10<sup>%d</sup>" % (m, int(e))
    return ("%.2g" % p) if p < 0.1 else ("%.2f" % p)


def fmt_n(x):
    return "{:,}".format(int(x)).replace(",", " ") if x is not None else "NA"


def t(en, fr):
    """Text in both languages; CSS shows the one chosen."""
    return '<span class="en">%s</span><span class="fr" lang="fr">%s</span>' % (en, fr)


class Results:
    def __init__(self, root):
        self.root = root

    def path(self, *p):
        return os.path.join(self.root, *p)

    def table(self, *p):
        return read_tsv(self.path(*p))


# ---------------------------------------------------------------- metrics

def metrics(R, figdir):
    """Key numbers of the run, for the text. Missing ones stay None."""
    M = {}
    us = R.table("reports", "urbs_summary.tsv") or []
    for r in us:
        M["urbs_%s_%s" % (r["genotype"], r["metric"])] = num(r["value"])
    rs = R.table("reports", "read_summary.tsv") or []
    reads = {(r["sample"], r["step"]): num(r["reads"]) for r in rs}
    M["raw_30S_WT"] = reads.get(("30S_WT", "1_raw"))
    M["trim_30S_WT"] = reads.get(("30S_WT", "2_trimmed"))
    M["norrna_30S_WT"] = reads.get(("30S_WT", "3_not_rrna"))
    M["aligned"] = {s: reads.get((s, "4_aligned_mapq")) for s in ("30S_WT", "30S_rbfA", "30S_ksgA", "70S_WT", "70S_rbfA", "70S_ksgA")}
    rare = R.table("08_urbs", "genotypes", "rarefaction.tsv") or []
    for g in ("rbfA", "ksgA"):
        v = sorted(num(r["urbs_fdr"]) for r in rare if r["genotype"] == g)
        M["rare_" + g] = v[len(v) // 2] if v else None
        M["rare_range_" + g] = (v[0], v[-1]) if v else None
    seeds = R.table("reports", "seed_summary.tsv") or []
    S = {(r["source"], r["key"], r["metric"]): r for r in seeds}
    M["seeds"] = S
    acc = R.table("10_access", "start_summary.tsv") or []
    A = {(r["genotype"], r["test"], r["group"], r["reference"], r["metric"]): num(r["value"]) for r in acc}
    k = ("WT", "between_genes", "uRBS_fdr_FarUTR", "no_site")
    M["start_gc"] = A.get(k + ("median_dG_open_gc_start",))
    M["start_gc_ref"] = A.get(k + ("median_dG_open_gc_start_reference",))
    M["start_p"] = A.get(k + ("mann_whitney_p_dG_open_gc_start",))
    M["start_n"] = A.get(k + ("n_dG_open_gc_start",))
    cs = R.table("12_conservation", "conservation_summary.tsv") or []
    C = {(r["genotype"], r["threshold"], r["group"], r["species"], r["metric"]): num(r["value"]) for r in cs}
    M["cons"] = C
    c4 = read_tsv(os.path.join(figdir, "C4_overlap_counts.tsv")) or []
    M["c4"] = {r["class"]: r for r in c4}
    ms = R.table("reports", "motif_seed_summary.tsv") or []
    M["motif_seeds"] = {(r["genotype"], r["set"], r["control"]): r for r in ms}
    cand = R.table("13_candidates", "candidates.tsv") or []
    M["cand"] = cand
    M["urbs_sites"] = R.table("08_urbs", "urbs_sites.tsv") or []
    M["usd_sites"] = {r["id"]: r for r in (R.table("09_usd", "usd_sites.tsv") or []) if r.get("genotype") == "WT"}
    M["c4_matches"] = read_tsv(os.path.join(figdir, "C4_30Sseq_uRBS_matches.tsv")) or []
    return M


def seed(M, source, key, metric):
    r = M["seeds"].get((source, key, metric))
    if not r:
        return None, None, None
    return num(r["seed_1"]), num(r["median"]), r.get("seeds_p_le_0.05")


# ---------------------------------------------------------------- content

STATUS = {
    "same":     t("as in 30S-seq", "comme dans 30S-seq"),
    "adjusted": t("adjusted to these data", "adapté à ces données"),
    "new":      t("new: my design", "nouveau : ma proposition"),
    "added":    t("added in this implementation", "ajouté dans cette mise en œuvre"),
}


def steps(M):
    s = []
    g = lambda k: M.get(k)
    pct = lambda a, b: ("%.0f %%" % (100 * a / b)) if a and b else "NA"

    s.append(("7", "adjusted", t("Adapter trimming", "Découpage des adaptateurs"),
              t("cutadapt removes the TruSeq small RNA adapter and low-quality ends; reads of 12 nt or more are kept.",
                "cutadapt retire l'adaptateur TruSeq small RNA et les extrémités de faible qualité ; les lectures de 12 nt ou plus sont gardées."),
              t("Unwrapping each sweet before weighing it.", "Retirer l'emballage de chaque bonbon avant de le peser."),
              t("%s of the raw WT 30S reads kept." % pct(g("trim_30S_WT"), g("raw_30S_WT")),
                "%s des lectures brutes 30S WT gardées." % pct(g("trim_30S_WT"), g("raw_30S_WT")))))
    s.append(("8", "same", t("ncRNA removal", "Retrait des ARNnc"),
              t("Reads from rRNA, tRNA and other ncRNA are removed with Bowtie2 and counted per feature (initiator vs elongator tRNA, figure A3).",
                "Les lectures d'ARNr, d'ARNt et d'autres ARNnc sont retirées avec Bowtie2 et comptées par élément (ARNt initiateur ou élongateur, figure A3)."),
              t("Taking the straw out of the sack before counting the grain.", "Retirer la paille du sac avant de compter le grain."),
              t("%s of the trimmed WT 30S reads are not ncRNA." % pct(g("norrna_30S_WT"), g("trim_30S_WT")),
                "%s des lectures 30S WT découpées ne sont pas des ARNnc." % pct(g("norrna_30S_WT"), g("trim_30S_WT")))))
    s.append(("9–10", "adjusted", t("Alignment and filtering", "Alignement et filtrage"),
              t("Bowtie2 end-to-end, --very-sensitive, reads of 12 nt or more, MAPQ ≥ 10. No UMIs in these libraries, so no deduplication.",
                "Bowtie2 end-to-end, --very-sensitive, lectures de 12 nt ou plus, MAPQ ≥ 10. Pas d'UMI dans ces banques, donc pas de déduplication."),
              t("Finding the page each cut-out sentence comes from; a vote counts only if you know which ballot box it came from.",
                "Retrouver la page d'où vient chaque phrase découpée ; un vote ne compte que si l'on sait de quelle urne il vient."),
              t("%s aligned WT 30S reads; the mutant 30S libraries are 8 to 16 times smaller." % fmt_n(g("aligned").get("30S_WT")),
                "%s lectures 30S WT alignées ; les banques 30S des mutants sont 8 à 16 fois plus petites." % fmt_n(g("aligned").get("30S_WT")))))
    s.append(("11", "new", t("Footprint quality", "Qualité des empreintes"),
              t("Footprint lengths per fraction and the ends of the reads around start codons: which end marks the ribosome best.",
                "Longueurs des empreintes par fraction et extrémités des lectures autour des codons d'initiation : quelle extrémité marque le mieux le ribosome."),
              t("The shadow of an object: one edge is sharp and the other blurred. Measure from the sharp one.",
                "L'ombre d'un objet : un bord est net, l'autre flou. On mesure depuis le bord net."),
              t("30S footprints are short (about 14 nt), 70S at about 15, 30 and 40 nt (A1); the 3′ end is the sharp edge (A2).",
                "Les empreintes 30S sont courtes (environ 14 nt), les 70S vers 15, 30 et 40 nt (A1) ; l'extrémité 3′ est le bord net (A2).")))
    s.append(("12–14", "adjusted", t("Coverage, tracks and regions", "Couverture, pistes et régions"),
              t("5′, 3′ and full coverage per strand (bigWig), and reads around every annotated start codon in the regions of 30S-seq: FarUTR, PreStart, Start, ORF.",
                "Couverture 5′, 3′ et complète par brin (bigWig), et lectures autour de chaque codon d'initiation annoté, dans les régions de 30S-seq : FarUTR, PreStart, Start, ORF."),
              t("The relief map of the signal, and a street cut into named stretches: entrance, porch, hall, corridor.",
                "La carte en relief du signal, et une rue découpée en tronçons nommés : entrée, porche, hall, couloir."),
              t("Reads per gene and region (B1), metagene and 2D maps (A2, B4).",
                "Lectures par gène et par région (B1), métagènes et cartes 2D (A2, B4).")))
    s.append(("15", "new", t("uRBS with statistics", "uRBS avec statistiques"),
              t("30S peaks in each 5′ region (from the RegulonDB TSS); the 30S-seq rule (30S ≥ Start, 30S/70S ≥ 5), then an empirical FDR: each site against 200 permutations of its own gene's reads.",
                "Pics 30S dans chaque région 5′ (depuis le TSS de RegulonDB) ; la règle de 30S-seq (30S ≥ Start, 30S/70S ≥ 5), puis un FDR empirique : chaque site contre 200 permutations des lectures de son propre gène."),
              t("Going from “this player looks good” to “he is this much better, and out of 100 signings at most 5 will be a mistake”.",
                "Passer de « ce joueur a l'air bon » à « il est meilleur de tant, et sur 100 recrues, au plus 5 seront une erreur »."),
              t("The rule alone gives %s WT uRBS with an estimated FDR of %.0f %%; %s pass the FDR (uRBS_fdr: %s in FarUTR)." % (
                  fmt_n(g("urbs_WT_urbs")), 100 * (g("urbs_WT_rule_fdr_position") or 0), fmt_n(g("urbs_WT_urbs_fdr")), fmt_n(g("urbs_WT_urbs_fdr_FarUTR"))),
                "La règle seule donne %s uRBS WT avec un FDR estimé de %.0f %% ; %s passent le FDR (uRBS_fdr : %s en FarUTR)." % (
                  fmt_n(g("urbs_WT_urbs")), 100 * (g("urbs_WT_rule_fdr_position") or 0), fmt_n(g("urbs_WT_urbs_fdr")), fmt_n(g("urbs_WT_urbs_fdr_FarUTR"))))))
    s.append(("15b", "added", t("Genotypes at equal depth", "Génotypes à profondeur égale"),
              t("The wild type subsampled to the depth of each mutant and called again; the wild-type sites counted in each mutant.",
                "Le type sauvage sous-échantillonné à la profondeur de chaque mutant puis analysé à nouveau ; les sites du type sauvage comptés dans chaque mutant."),
              t("Comparing two catches with nets of the same size: if the mutant brings fewer fish, it is not because its net was smaller.",
                "Comparer deux pêches avec des filets de même taille : si le mutant ramène moins de poissons, ce n'est pas parce que son filet était plus petit."),
              t("At ΔrbfA depth the wild type gives %s uRBS_fdr (median) against %s in ΔrbfA; at ΔksgA depth %s against %s (C2)." % (
                  fmt_n(g("rare_rbfA")), fmt_n(g("urbs_rbfA_urbs_fdr")), fmt_n(g("rare_ksgA")), fmt_n(g("urbs_ksgA_urbs_fdr"))),
                "À la profondeur de ΔrbfA, le type sauvage donne %s uRBS_fdr (médiane) contre %s chez ΔrbfA ; à celle de ΔksgA, %s contre %s (C2)." % (
                  fmt_n(g("rare_rbfA")), fmt_n(g("urbs_rbfA_urbs_fdr")), fmt_n(g("rare_ksgA")), fmt_n(g("urbs_ksgA_urbs_fdr"))))))
    p1, pm, ns = seed(M, "usd_summary", "WT:FarUTR:uRBS_fdr", "mann_whitney_p_dG_excess")
    pdg, _, _ = seed(M, "usd_summary", "WT:FarUTR:uRBS_fdr", "mann_whitney_p_dG")
    s.append(("16", "adjusted", t("uSD and the anti-SD", "uSD et l'anti-SD"),
              t("Each site paired with the 3′ end of the 16S rRNA (RNAduplex), against background windows and shuffled copies of itself (the composition control); SD-like motif classes as in 30S-seq (B7).",
                "Chaque site apparié à l'extrémité 3′ de l'ARNr 16S (RNAduplex), contre des fenêtres de fond et des copies mélangées de lui-même (le contrôle de composition) ; classes de motifs de type SD comme dans 30S-seq (B7)."),
              t("Velcro: not only whether it has hooks, but how many kilos it holds.",
                "Le velcro : pas seulement s'il a des crochets, mais combien de kilos il tient."),
              t("WT FarUTR uRBS_fdr pair better than background (p = %s) and beyond their composition in %s of 10 draws (median p = %s)." % (fmt_p(pdg), ns, fmt_p(pm)),
                "Les uRBS_fdr FarUTR du WT s'apparient mieux que le fond (p = %s) et au-delà de leur composition dans %s tirages sur 10 (p médiane = %s)." % (fmt_p(pdg), ns, fmt_p(pm)))))
    s.append(("16–18", "added", t("Ten random draws", "Dix tirages au sort"),
              t("Steps 16–18 run with 10 seeds: background windows, shuffles and matched sets change with each; every p-value is reported over the 10 draws.",
                "Les étapes 16 à 18 tournent avec 10 graines : fenêtres de fond, mélanges et ensembles appariés changent à chaque fois ; chaque p est rapportée sur les 10 tirages."),
              t("Repeating the draw ten times: what comes out every time was not luck.",
                "Refaire le tirage dix fois : ce qui sort à chaque fois n'était pas de la chance."),
              t("A result is read as robust when it holds in most draws (Robustness, below).",
                "Un résultat est jugé robuste quand il tient dans la plupart des tirages (Robustesse, plus bas).")))
    pa, _, nsa = seed(M, "access_summary", "WT:FarUTR:uRBS_fdr", "mann_whitney_p_acc")
    pg, pgm, nsg = seed(M, "access_summary", "WT:PreStart:uRBS_fdr", "mann_whitney_p_dG_open_gc")
    s.append(("17", "new", t("Structure and accessibility", "Structure et accessibilité"),
              t("Each 5′ region folded locally (RNAplfold, -W 150 -L 100): how open each site is, how much it costs to open, and anti-SD pairing plus opening (dG_total).",
                "Chaque région 5′ repliée localement (RNAplfold, -W 150 -L 100) : à quel point chaque site est ouvert, combien coûte son ouverture, et l'appariement à l'anti-SD plus l'ouverture (dG_total)."),
              t("Buildings with a jammed main door that have a side entrance. Do side entrances appear precisely in those buildings?",
                "Des immeubles dont la porte principale est coincée et qui ont une entrée latérale. Les entrées latérales apparaissent-elles justement dans ces immeubles ?"),
              t("FarUTR uRBS_fdr are less open than background (p = %s, %s/10 draws), as much as their G+C predicts; PreStart uRBS_fdr are more open than their composition predicts (median p = %s, %s/10) (C5, C6)." % (fmt_p(pa), nsa, fmt_p(pgm), nsg),
                "Les uRBS_fdr FarUTR sont moins ouverts que le fond (p = %s, %s/10 tirages), autant que leur G+C le prédit ; les uRBS_fdr PreStart sont plus ouverts que leur composition ne le prédit (p médiane = %s, %s/10) (C5, C6)." % (fmt_p(pa), nsa, fmt_p(pgm), nsg))))
    s.append(("17b", "new", t("The main door of each gene", "La porte principale de chaque gène"),
              t("The start region (−20 to +14) of every tested gene, with or without sites: is it harder to open in the genes that have a uRBS?",
                "La région d'initiation (−20 à +14) de chaque gène testé, avec ou sans sites : est-elle plus difficile à ouvrir dans les gènes qui ont un uRBS ?"),
              t("Before looking for side entrances, checking that the main door really is jammed.",
                "Avant de chercher des entrées latérales, vérifier que la porte principale est vraiment coincée."),
              t("Genes with a FarUTR uRBS_fdr: start region harder to open than its G+C predicts (median %+.2f against %+.2f kcal/mol in genes without sites, p = %s, n = %s)." % (g("start_gc") or 0, g("start_gc_ref") or 0, fmt_p(g("start_p")), fmt_n(g("start_n"))),
                "Gènes avec un uRBS_fdr FarUTR : région d'initiation plus difficile à ouvrir que son G+C ne le prédit (médiane %+.2f contre %+.2f kcal/mol pour les gènes sans site, p = %s, n = %s)." % (g("start_gc") or 0, g("start_gc_ref") or 0, fmt_p(g("start_p")), fmt_n(g("start_n"))))))
    mg = M["motif_seeds"].get(("WT", "PreStart", "background_gc"), {})
    mf = [M["motif_seeds"].get(("WT", "FarUTR", c), {}) for c in ("background", "background_gc", "shuffled")]
    far_sd = sum(int(r.get("seeds_sd_like") or 0) for r in mf)
    s.append(("18", "new", t("De novo motifs", "Motifs de novo"),
              t("STREME on the sites against three controls: background of the same length and region, the same matched for G+C, and dinucleotide shuffles; SD-like and A/U-rich motifs flagged.",
                "STREME sur les sites contre trois contrôles : fond de même longueur et région, le même apparié en G+C, et des mélanges de dinucléotides ; motifs de type SD et riches en A/U signalés."),
              t("A word is only “frequent” if you compare it with a similar text, not with the dictionary.",
                "Un mot n'est « fréquent » que si on le compare à un texte semblable, pas au dictionnaire."),
              t("PreStart sites carry an SD motif after G+C matching in %s of 10 draws; FarUTR sites never give an SD-like motif (%d draws with one)." % (mg.get("seeds_sd_like", "NA"), far_sd),
                "Les sites PreStart portent un motif SD après appariement en G+C dans %s tirages sur 10 ; les sites FarUTR ne donnent jamais de motif de type SD (%d tirages avec un tel motif)." % (mg.get("seeds_sd_like", "NA"), far_sd))))
    C = M["cons"]
    oe = lambda grp: C.get(("WT", "4", grp, "gradient", "obs_exp"))
    s.append(("19", "new", t("Conservation", "Conservation"),
              t("Orthologs in 11 Enterobacterales and Synechocystis (DIAMOND reciprocal best hits): is the uSD kept at the same distance from the start, more than other SD-like motifs?",
                "Orthologues dans 11 Enterobacterales et Synechocystis (meilleurs hits réciproques DIAMOND) : l'uSD est-il gardé à la même distance du départ, plus que les autres motifs de type SD ?"),
              t("If the side entrance is in the same place in buildings of several cities, it is probably not chance.",
                "Si l'entrée latérale est au même endroit dans les immeubles de plusieurs villes, ce n'est probablement pas un hasard."),
              t("The canonical SD is conserved %.1f× chance (positive control); the uSD %.1f×, other FarUTR motifs %.1f× (p = %s, %s uSD: little power) (C7, C8)." % (
                  oe("canonical") or 0, oe("uSD") or 0, oe("other_all") or 0, fmt_p(C.get(("WT", "4", "uSD|other_all", "gradient", "mann_whitney_p_excess"))), fmt_n(C.get(("WT", "4", "uSD", "gradient", "motifs")))),
                "Le SD canonique est conservé %.1f× le hasard (contrôle positif) ; l'uSD %.1f×, les autres motifs FarUTR %.1f× (p = %s, %s uSD : peu de puissance) (C7, C8)." % (
                  oe("canonical") or 0, oe("uSD") or 0, oe("other_all") or 0, fmt_p(C.get(("WT", "4", "uSD|other_all", "gradient", "mann_whitney_p_excess"))), fmt_n(C.get(("WT", "4", "uSD", "gradient", "motifs")))))))
    top = [r["gene"] for r in M["cand"] if r.get("genotype") == "WT" and r.get("region") == "FarUTR"][:3]
    s.append(("20", "new", t("Ranked candidates", "Candidats classés"),
              t("Every uRBS with the evidence of steps 15–19 side by side, turned into percentiles and ranked within genotype and region.",
                "Chaque uRBS avec les preuves des étapes 15 à 19 côte à côte, converties en percentiles et classées par génotype et région."),
              t("Triage in an emergency room: not everyone at once, in order of priority.",
                "Le tri aux urgences : pas tout le monde à la fois, par ordre de priorité."),
              t("%s uRBS ranked; WT FarUTR first: %s (table below)." % (fmt_n(len(M["cand"])), ", ".join("<i>%s</i>" % x for x in top)),
                "%s uRBS classés ; en tête en FarUTR WT : %s (tableau plus bas)." % (fmt_n(len(M["cand"])), ", ".join("<i>%s</i>" % x for x in top)))))
    c4 = M["c4"]
    if c4:
        f, o = c4.get("uRBS_fdr", {}), c4.get("site", {})
        s.append(("C4", "added", t("Independent validation", "Validation indépendante"),
                  t("The WT FarUTR sites against the 806 uRBS of 30S-seq (" + JAGODNIK_2025 + ", Table 3): independent data, protocol and laboratory.",
                    "Les sites FarUTR du WT contre les 806 uRBS de 30S-seq (" + JAGODNIK_2025 + ", tableau 3) : données, protocole et laboratoire indépendants."),
                  t("Two witnesses who have never met point at the same door.",
                    "Deux témoins qui ne se sont jamais rencontrés désignent la même porte."),
                  t("%s of %s uRBS_fdr fall on a 30S-seq uRBS, against %s of %s other sites (p = %s)." % (f.get("on_30Sseq_uRBS"), f.get("sites"), o.get("on_30Sseq_uRBS"), o.get("sites"), fmt_p(num(f.get("fisher_p_vs_other_sites")))),
                    "%s uRBS_fdr sur %s tombent sur un uRBS de 30S-seq, contre %s sur %s pour les autres sites (p = %s)." % (f.get("on_30Sseq_uRBS"), f.get("sites"), o.get("on_30Sseq_uRBS"), o.get("sites"), fmt_p(num(f.get("fisher_p_vs_other_sites")))))))
    return s


def findings(M):
    """Cards: (verdict, title, text, figure ids)."""
    C, c4 = M["cons"], M["c4"]
    p1, pm, ns = seed(M, "usd_summary", "WT:FarUTR:uRBS_fdr", "mann_whitney_p_dG_excess")
    f, o = c4.get("uRBS_fdr", {}), c4.get("site", {})
    cards = [
        ("yes", t("Statistics clean up the uRBS", "La statistique fait le tri des uRBS"),
         t("The 30S-seq rule alone has an estimated FDR of %.0f %% here; the per-gene permutations keep %s of %s WT uRBS." % (100 * (M.get("urbs_WT_rule_fdr_position") or 0), fmt_n(M.get("urbs_WT_urbs_fdr")), fmt_n(M.get("urbs_WT_urbs"))),
           "La règle de 30S-seq seule a ici un FDR estimé de %.0f %% ; les permutations par gène gardent %s des %s uRBS WT." % (100 * (M.get("urbs_WT_rule_fdr_position") or 0), fmt_n(M.get("urbs_WT_urbs_fdr")), fmt_n(M.get("urbs_WT_urbs")))), "B6"),
        ("yes", t("Found again by 30S-seq", "Retrouvés par 30S-seq"),
         t("%s of %s WT FarUTR uRBS_fdr fall on a 30S-seq uRBS, about twice the rate of other 30S sites (%s of %s; p = %s)." % (f.get("on_30Sseq_uRBS"), f.get("sites"), o.get("on_30Sseq_uRBS"), o.get("sites"), fmt_p(num(f.get("fisher_p_vs_other_sites")))),
           "%s des %s uRBS_fdr FarUTR du WT tombent sur un uRBS de 30S-seq, environ deux fois plus que les autres sites 30S (%s sur %s ; p = %s)." % (f.get("on_30Sseq_uRBS"), f.get("sites"), o.get("on_30Sseq_uRBS"), o.get("sites"), fmt_p(num(f.get("fisher_p_vs_other_sites"))))), "C4"),
        ("yes", t("The mutants lose uRBS", "Les mutants perdent des uRBS"),
         t("At equal depth the wild type gives %s (ΔrbfA depth) and %s (ΔksgA depth) uRBS_fdr; the mutants give %s and %s." % (fmt_n(M.get("rare_rbfA")), fmt_n(M.get("rare_ksgA")), fmt_n(M.get("urbs_rbfA_urbs_fdr")), fmt_n(M.get("urbs_ksgA_urbs_fdr"))),
           "À profondeur égale, le type sauvage donne %s (profondeur de ΔrbfA) et %s (profondeur de ΔksgA) uRBS_fdr ; les mutants en donnent %s et %s." % (fmt_n(M.get("rare_rbfA")), fmt_n(M.get("rare_ksgA")), fmt_n(M.get("urbs_rbfA_urbs_fdr")), fmt_n(M.get("urbs_ksgA_urbs_fdr")))), "C2"),
        ("yes", t("A jammed main door", "Une porte principale coincée"),
         t("Genes with a FarUTR uRBS_fdr have a start region harder to open than its G+C predicts (p = %s, n = %s): the direction of the hypothesis, without multiple-testing correction." % (fmt_p(M.get("start_p")), fmt_n(M.get("start_n"))),
           "Les gènes avec un uRBS_fdr FarUTR ont une région d'initiation plus difficile à ouvrir que son G+C ne le prédit (p = %s, n = %s) : le sens de l'hypothèse, sans correction pour tests multiples." % (fmt_p(M.get("start_p")), fmt_n(M.get("start_n")))), "C5"),
        ("partial", t("Anti-SD pairing beyond composition", "Appariement anti-SD au-delà de la composition"),
         t("FarUTR uRBS_fdr pair with the anti-SD beyond their composition in %s of 10 draws (median p = %s); in PreStart most of the pairing follows G+C." % (ns, fmt_p(pm)),
           "Les uRBS_fdr FarUTR s'apparient à l'anti-SD au-delà de leur composition dans %s tirages sur 10 (p médiane = %s) ; en PreStart, l'appariement suit surtout le G+C." % (ns, fmt_p(pm))), "B7"),
        ("no", t("uSD position not more conserved", "Position de l'uSD pas plus conservée"),
         t("The uSD keeps its position in related bacteria %.1f× chance, other FarUTR SD-like motifs %.1f× (p = %s): no clear difference, with only %s uSD." % (C.get(("WT", "4", "uSD", "gradient", "obs_exp")) or 0, C.get(("WT", "4", "other_all", "gradient", "obs_exp")) or 0, fmt_p(C.get(("WT", "4", "uSD|other_all", "gradient", "mann_whitney_p_excess"))), fmt_n(C.get(("WT", "4", "uSD", "gradient", "motifs")))),
           "L'uSD garde sa position chez les bactéries apparentées %.1f× le hasard, les autres motifs SD FarUTR %.1f× (p = %s) : pas de différence nette, avec seulement %s uSD." % (C.get(("WT", "4", "uSD", "gradient", "obs_exp")) or 0, C.get(("WT", "4", "other_all", "gradient", "obs_exp")) or 0, fmt_p(C.get(("WT", "4", "uSD|other_all", "gradient", "mann_whitney_p_excess"))), fmt_n(C.get(("WT", "4", "uSD", "gradient", "motifs"))))), "C8"),
    ]
    return cards


def question_html(M):
    """Section 1: why the analysis, the central question and the questions each part answers."""
    f = M["c4"].get("uRBS_fdr", {})
    qs = [
        ("P1", t("Are there upstream 30S sites in independent data, once chance is ruled out?",
                 "Y a-t-il des sites 30S en amont dans des données indépendantes, une fois le hasard écarté ?"),
         "15 · 15b", "yes",
         t("Yes: %s of %s WT uRBS pass the per-gene permutations, and %s of %s FarUTR uRBS_fdr fall on a 30S-seq uRBS." % (fmt_n(M.get("urbs_WT_urbs_fdr")), fmt_n(M.get("urbs_WT_urbs")), f.get("on_30Sseq_uRBS"), f.get("sites")),
           "Oui : %s des %s uRBS WT passent les permutations par gène, et %s des %s uRBS_fdr FarUTR tombent sur un uRBS de 30S-seq." % (fmt_n(M.get("urbs_WT_urbs_fdr")), fmt_n(M.get("urbs_WT_urbs")), f.get("on_30Sseq_uRBS"), f.get("sites"))),
         ["B6", "C4"]),
        ("P2", t("Do they need a mature 30S?", "Ont-ils besoin d'une 30S mature ?"),
         "15b", "yes",
         t("The ΔrbfA and ΔksgA mutants, whose 30S matures badly, keep far fewer uRBS at equal depth; one library each (n = 1).",
           "Les mutants ΔrbfA et ΔksgA, dont la 30S mûrit mal, gardent beaucoup moins d'uRBS à profondeur égale ; une banque chacun (n = 1)."),
         ["C2"]),
        ("P3", t("Does the 30S recognise them through a Shine-Dalgarno-like motif?", "La 30S les reconnaît-elle par un motif de type Shine-Dalgarno ?"),
         "16 · 18", "partial",
         t("In part: FarUTR uRBS pair with the anti-SD beyond their composition in most draws; in PreStart the pairing follows G+C.",
           "En partie : les uRBS FarUTR s'apparient à l'anti-SD au-delà de leur composition dans la plupart des tirages ; en PreStart, l'appariement suit le G+C."),
         ["B7"]),
        ("P4", t("Are they a side entrance: an open upstream site when the start region is folded?",
                 "Sont-ils une entrée latérale : un site ouvert en amont quand la région d'initiation est repliée ?"),
         "17 · 17b", "yes",
         t("In the expected direction, but fragile: p = %s with n = %s genes, without correction for multiple tests." % (fmt_p(M.get("start_p")), fmt_n(M.get("start_n"))),
           "Dans le sens attendu, mais fragile : p = %s avec n = %s gènes, sans correction pour tests multiples." % (fmt_p(M.get("start_p")), fmt_n(M.get("start_n")))),
         ["C5"]),
        ("P5", t("Are they kept in related bacteria?", "Sont-ils gardés chez des bactéries proches ?"),
         "19", "no",
         t("No clear difference from other SD-like motifs, with too few uSD to tell: no power, not a negative result.",
           "Pas de différence nette avec les autres motifs SD, avec trop peu d'uSD pour trancher : sans puissance, pas un résultat négatif."),
         ["C8"]),
    ]
    rows = "".join(
        '<li class="q"><span class="qid">%s</span><div><p class="qq">%s</p><p class="qa"><span class="verdict %s">%s</span> %s '
        '<span class="qsteps">%s %s · %s</span></p></div></li>'
        % (qid, q, v, VERDICT[v], a, t("Steps", "Étapes"), st,
           " ".join('<a href="#fig-%s">%s</a>' % (x, x) for x in figs))
        for qid, q, st, v, a, figs in qs)
    return ('<div class="qwrap"><div class="qctx">'
            '<h3 class="serif">%s</h3><p>%s</p><p>%s</p></div>'
            '<blockquote class="qmain"><span class="k">%s</span>%s</blockquote>'
            '<h3 class="serif">%s</h3><ol class="qs">%s</ol>'
            '<p class="qout"><b>%s</b> %s</p></div>'
            % (t("Why it matters", "Pourquoi c'est important"),
               t("In bacteria, the textbook model says the small ribosomal subunit (30S) lands right on the start region: its 16S rRNA pairs with the "
                 "Shine-Dalgarno (SD) motif a few nucleotides before the start codon (" + SHINE_1974 + "). Yet many mRNAs have long 5′ UTRs and weak or no SD, and some "
                 "start regions are folded. Early studies found <i>standby sites</i>, upstream spots where the 30S waits before it reaches the start (" + DESMIT_2003 + ").",
                 "Chez les bactéries, le modèle classique veut que la petite sous-unité du ribosome (30S) se pose directement sur la région d'initiation : "
                 "son ARNr 16S s'apparie au motif Shine-Dalgarno (SD), quelques nucléotides avant le codon d'initiation (" + SHINE_1974 + "). Pourtant beaucoup d'ARNm ont de "
                 "longues 5′ UTR et un SD faible ou absent, et certaines régions d'initiation sont repliées. Des études pionnières ont trouvé des "
                 "<i>sites d'attente</i> (standby sites), en amont, où la 30S patiente avant d'atteindre l'initiation (" + DESMIT_2003 + ")."),
               t("30S-seq (" + JAGODNIK_2025 + ") mapped where the 30S binds across the <i>E. coli</i> transcriptome and found hundreds of upstream "
                 "binding sites (uRBS), some more than 100 nt before the start, several of which change expression. Here I ask the same question with "
                 "independent public data (" + SHARMA_2019 + ") that also include two mutants of 30S maturation, ΔrbfA and ΔksgA.",
                 "30S-seq (" + JAGODNIK_2025 + ") a cartographié où se fixe la 30S sur tout le transcriptome d'<i>E. coli</i> et a trouvé des centaines "
                 "de sites de fixation en amont (uRBS), parfois à plus de 100 nt de l'initiation, dont plusieurs modifient l'expression. Ici je pose la "
                 "même question avec des données publiques indépendantes (" + SHARMA_2019 + "), qui incluent aussi deux mutants de la maturation "
                 "de la 30S, ΔrbfA et ΔksgA."),
               t("Central question", "Question centrale"),
               t("Does the <i>E. coli</i> 30S often bind the 5′ UTR far from the start, and do these sites act as a side entrance when the start region is folded?",
                 "La 30S d'<i>E. coli</i> se fixe-t-elle souvent dans la 5′ UTR loin de l'initiation, et ces sites servent-ils d'entrée latérale quand la région d'initiation est repliée ?"),
               t("What each part of the analysis answers", "Ce à quoi répond chaque partie de l'analyse"), rows,
               t("Out of reach with these data:", "Hors de portée avec ces données :"),
               t("whether the uRBS change how much protein is made, and how the 30S then reaches the start codon. Both need experiments such as the reporters of 30S-seq.",
                 "si les uRBS changent la quantité de protéine produite, et comment la 30S atteint ensuite le codon d'initiation. Les deux demandent des expériences, comme les rapporteurs de 30S-seq.")))


VERDICT = {"yes": t("supports", "conforte"), "partial": t("partly", "en partie"), "no": t("does not support", "ne conforte pas")}

# Figures: id -> (short title EN, FR)
FIG_TITLES = {
    "A1_footprint_lengths": ("Footprint lengths", "Longueur des empreintes"),
    "A3_trna_initiator": ("Initiator vs elongator tRNA", "ARNt initiateur et élongateurs"),
    "B1_read_fates": ("Where the reads go", "Où vont les lectures"),
    "A2b_metagene_clean_WT": ("Read ends by length, each length on its own scale", "Extrémités par longueur, chaque longueur à sa propre échelle"),
    "A2_metagene_WT": ("Read ends around start codons, WT", "Extrémités autour des codons d'initiation, WT"),
    "A2_metagene_all_samples": ("Read ends, every sample", "Extrémités, tous les échantillons"),
    "B3_global_footprint": ("Global footprint", "Empreinte globale"),
    "B4_ends_2d": ("5′ vs 3′ ends, 2D map", "Extrémités 5′ et 3′, carte 2D"),
    "B4_projections": ("5′ and 3′ ends, projections", "Extrémités 5′ et 3′, projections"),
    "C1_metagene_genotypes": ("Footprint ends, wild type and mutants", "Extrémités des empreintes, sauvage et mutants"),
    "B5_enriched_sites": ("Enriched sites per region", "Sites enrichis par région"),
    "B6_ranking_WT": ("Sites ranked by 30S/70S", "Sites classés par 30S/70S"),
    "B6_positions": ("Positions of the uRBS", "Positions des uRBS"),
    "B2_gene_profiles_WT": ("Named gene profiles", "Profils de gènes"),
    "C2_urbs_genotypes": ("uRBS per genotype at equal depth", "uRBS par génotype à profondeur égale"),
    "C3_sites_in_mutants": ("Wild-type sites in the mutants", "Sites du sauvage chez les mutants"),
    "C4_overlap_30Sseq_WT": ("Overlap with the 30S-seq uRBS", "Recouvrement avec les uRBS de 30S-seq"),
    "C4b_30Sseq_recovery_WT": ("The 30S-seq uRBS in these data", "Les uRBS de 30S-seq dans ces données"),
    "B7_sd_motifs_WT": ("SD-like motifs in the uRBS", "Motifs de type SD dans les uRBS"),
    "B7_sd_types_WT": ("SD-like motif types", "Types de motifs SD"),
    "B8_prestart_ranking_WT": ("PreStart ranking and AGGAG", "Classement PreStart et AGGAG"),
    "C5_accessibility_WT": ("Accessibility of the sites", "Accessibilité des sites"),
    "C6_pairing_opening_WT": ("Pairing against opening cost", "Appariement et coût d'ouverture"),
    "C7_conservation_species_WT": ("Conservation per genome", "Conservation par génome"),
    "C8_conservation_excess_WT": ("Excess conservation per motif", "Excès de conservation par motif"),
}

SECTIONS = [
    ("quality", t("Data quality", "Qualité des données"),
     t("Are these libraries usable for the question? Footprint lengths, tRNA and where the reads go.",
       "Ces banques sont-elles utilisables pour la question ? Longueur des empreintes, ARNt et destination des lectures."),
     ["A1_footprint_lengths", "A3_trna_initiator", "B1_read_fates"], []),
    ("where", t("Where the 30S sits", "Où se pose la 30S"),
     t("The 30S queues upstream of the start codon; C1 asks whether that queue changes in the mutants.",
       "La 30S fait la queue en amont du codon d'initiation ; C1 demande si cette queue change chez les mutants."),
     ["A2b_metagene_clean_WT", "A2_metagene_WT", "A2_metagene_all_samples", "B3_global_footprint", "B4_ends_2d", "B4_projections"], ["C1_metagene_genotypes"]),
    ("urbs", t("Upstream 30S binding sites", "Sites de fixation de la 30S en amont"),
     t("Sites called with the 30S-seq rule and an empirical FDR (step 15), and what happens to them in ΔrbfA and ΔksgA (15b).",
       "Sites appelés avec la règle de 30S-seq et un FDR empirique (étape 15), et ce qu'ils deviennent chez ΔrbfA et ΔksgA (15b)."),
     ["B5_enriched_sites", "B6_ranking_WT", "B6_positions", "B2_gene_profiles_WT"], ["C2_urbs_genotypes", "C3_sites_in_mutants"]),
    ("validation", t("Validation with 30S-seq", "Validation avec 30S-seq"),
     t("An independent dataset with another protocol: do the uRBS called here coincide with theirs?",
       "Un jeu de données indépendant, avec un autre protocole : les uRBS appelés ici coïncident-ils avec les leurs ?"),
     ["C4_overlap_30Sseq_WT", "C4b_30Sseq_recovery_WT"], []),
    ("usd", t("Shine-Dalgarno-like motifs", "Motifs de type Shine-Dalgarno"),
     t("Do the uRBS carry an SD-like motif that pairs with the anti-SD of the 16S rRNA (steps 16 and 18)?",
       "Les uRBS portent-ils un motif de type SD qui s'apparie à l'anti-SD de l'ARNr 16S (étapes 16 et 18) ?"),
     ["B7_sd_motifs_WT", "B7_sd_types_WT", "B8_prestart_ranking_WT"], []),
    ("access", t("Structure and accessibility", "Structure et accessibilité"),
     t("Are the uRBS open side entrances, and is the main door of their gene jammed (steps 17 and 17b)?",
       "Les uRBS sont-ils des entrées latérales ouvertes, et la porte principale de leur gène est-elle coincée (étapes 17 et 17b) ?"),
     [], ["C5_accessibility_WT", "C6_pairing_opening_WT"]),
    ("conservation", t("Conservation", "Conservation"),
     t("Is the uSD kept at the same distance from the start in related bacteria (step 19)?",
       "L'uSD est-il gardé à la même distance du départ chez les bactéries apparentées (étape 19) ?"),
     [], ["C7_conservation_species_WT", "C8_conservation_excess_WT"]),
]

LIMITS = [
    t("One library per fraction and genotype (n = 1): no biological replicates, so p-values describe this library, not the biological variation.",
      "Une banque par fraction et par génotype (n = 1) : pas de réplicats biologiques, les p décrivent cette banque, pas la variation biologique."),
    t("The mutant 30S libraries are 8 to 16 times shallower than the wild type: fewer genes can be tested (C2 compares at equal depth).",
      "Les banques 30S des mutants sont 8 à 16 fois moins profondes que celle du sauvage : moins de gènes testables (C2 compare à profondeur égale)."),
    t("No Free-30S / translating-30S split as in 30S-seq: 30S/70S stands in for 30S enrichment, without RNA-seq normalisation.",
      "Pas de séparation 30S libres / 30S en traduction comme dans 30S-seq : 30S/70S remplace l'enrichissement en 30S, sans normalisation par RNA-seq."),
    t("5′ regions start at the confirmed RegulonDB TSS: genes without one are not tested, and the most distal TSS of 30S-seq can lie further upstream.",
      "Les régions 5′ partent du TSS confirmé de RegulonDB : les gènes sans TSS ne sont pas testés, et le TSS le plus distal de 30S-seq peut être plus en amont."),
    t("Micrococcal nuclease cuts preferentially at A/U: read ends and A/U-rich motifs at site edges can reflect the enzyme.",
      "La nucléase micrococcique coupe de préférence aux A/U : les extrémités des lectures et les motifs riches en A/U aux bords des sites peuvent refléter l'enzyme."),
    t("The candidate score weighs each evidence equally: the table keeps every column so that the team can weigh them otherwise.",
      "Le score des candidats pèse chaque preuve de façon égale : le tableau garde toutes les colonnes pour que l'équipe les pondère autrement."),
]

SHEETS = [
    ("Reads", ("reports", "read_summary.tsv"), "Reads kept at each step, per library.", "Lectures gardées à chaque étape, par banque."),
    ("ncRNA counts", ("02_rrna", "ncrna_counts.tsv"), "Reads per ncRNA feature (step 8).", "Lectures par ARNnc (étape 8)."),
    ("Footprint lengths", ("04_footprint_qc", "footprint_lengths.tsv"), "Footprint length distribution per library (step 11).", "Distribution des longueurs d'empreinte par banque (étape 11)."),
    ("Start windows", ("reports", "start_windows_summary.tsv"), "Reads around start codons per region (step 14).", "Lectures autour des codons d'initiation par région (étape 14)."),
    ("Genes and TSS", ("08_urbs", "gene_tss.tsv"), "TSS and 5′ region of each gene (step 15).", "TSS et région 5′ de chaque gène (étape 15)."),
    ("Tested genes", ("08_urbs", "tested_genes.tsv"), "Genes tested per genotype (step 15).", "Gènes testés par génotype (étape 15)."),
    ("Sites", ("08_urbs", "urbs_sites.tsv"), "Every site tested, with counts, ratios, uRBS call and FDR (step 15).", "Chaque site testé, avec comptages, ratios, appel uRBS et FDR (étape 15)."),
    ("uRBS summary", ("reports", "urbs_summary.tsv"), "Genes, sites, uRBS and FDR per genotype (step 15).", "Gènes, sites, uRBS et FDR par génotype (étape 15)."),
    ("Rarefaction", ("08_urbs", "genotypes", "rarefaction.tsv"), "Wild type subsampled to each mutant's depth (step 15b).", "Sauvage sous-échantillonné à la profondeur de chaque mutant (étape 15b)."),
    ("Sites in mutants", ("08_urbs", "genotypes", "site_comparison.tsv"), "Wild-type uRBS_fdr sites counted in each mutant (step 15b).", "Sites uRBS_fdr du sauvage comptés chez chaque mutant (étape 15b)."),
    ("Genotype tests", ("reports", "genotype_comparison.tsv"), "Sign tests over the sites (step 15b).", "Tests des signes sur les sites (étape 15b)."),
    ("Anti-SD windows", ("09_usd", "usd_sites.tsv"), "Sites and background windows: anti-SD duplex, shuffles, dG_excess (step 16, seed 1).", "Sites et fenêtres de fond : duplex anti-SD, mélanges, dG_excess (étape 16, graine 1)."),
    ("Anti-SD summary", ("09_usd", "usd_summary.tsv"), "Per genotype, region and class against background (step 16).", "Par génotype, région et classe contre le fond (étape 16)."),
    ("Accessibility windows", ("10_access", "access_sites.tsv"), "acc, dG_open, dG_open_gc, dG_total per window (step 17, seed 1).", "acc, dG_open, dG_open_gc, dG_total par fenêtre (étape 17, graine 1)."),
    ("Accessibility summary", ("10_access", "access_summary.tsv"), "Per genotype, region and class against background (step 17).", "Par génotype, région et classe contre le fond (étape 17)."),
    ("Start region", ("10_access", "start_access.tsv"), "Start region of every tested gene (step 17b).", "Région d'initiation de chaque gène testé (étape 17b)."),
    ("Start region tests", ("10_access", "start_summary.tsv"), "Between genes and within the mRNA (step 17b).", "Entre gènes et dans l'ARNm (étape 17b)."),
    ("Motif sets", ("11_motifs", "motif_sets.tsv"), "Sets and controls of STREME (step 18).", "Ensembles et contrôles de STREME (étape 18)."),
    ("Motifs", ("11_motifs", "motif_summary.tsv"), "Every motif: set, control, consensus, E-value, SD-like, A+U (step 18).", "Chaque motif : ensemble, contrôle, consensus, E-value, type SD, A+U (étape 18)."),
    ("Seeds", ("reports", "seed_summary.tsv"), "Every summary metric of steps 16–18 over the 10 draws.", "Chaque métrique résumée des étapes 16 à 18 sur les 10 tirages."),
    ("Motifs over seeds", ("reports", "motif_seed_summary.tsv"), "Significant, SD-like and A/U-rich motifs over the draws.", "Motifs significatifs, de type SD et riches en A/U sur les tirages."),
    ("Conservation panel", None, "Genomes of step 19, ordered by distance to E. coli.", "Génomes de l'étape 19, ordonnés par distance à E. coli."),
    ("Orthologs per genome", ("12_conservation", "ortholog_metrics.tsv"), "Reciprocal best hits per genome (step 19).", "Meilleurs hits réciproques par génome (étape 19)."),
    ("Conservation summary", ("12_conservation", "conservation_summary.tsv"), "Observed / expected per group and genome; tests (step 19).", "Observé / attendu par groupe et génome ; tests (étape 19)."),
    ("Conservation motifs", ("12_conservation", "conservation_motifs.tsv"), "Every motif in every genome (step 19).", "Chaque motif dans chaque génome (étape 19)."),
    ("Candidates", ("13_candidates", "candidates.tsv"), "Ranked uRBS with the evidence of steps 15–19 (step 20).", "uRBS classés avec les preuves des étapes 15 à 19 (étape 20)."),
    ("30S-seq overlap", "FIG:C4_overlap_counts.tsv", "WT FarUTR sites on a 30S-seq uRBS, by class (C4).", "Sites FarUTR du WT sur un uRBS de 30S-seq, par classe (C4)."),
    ("30S-seq uRBS here", "FIG:C4_30Sseq_uRBS_matches.tsv", "Each 30S-seq uRBS and what it became in these data (C4b).", "Chaque uRBS de 30S-seq et ce qu'il devient dans ces données (C4b)."),
    ("Software versions", ("pipeline_info", "software_versions.tsv"), "Tool versions per process.", "Versions des outils par processus."),
]


def build_workbook(R, figdir, out_path, run_date):
    wb = Workbook()
    contents = []
    for name, src, en, fr in SHEETS:
        if src is None:
            path = os.path.join(REPO, "assets", "conservation_panel.tsv")
        elif isinstance(src, str) and src.startswith("FIG:"):
            path = os.path.join(figdir, src[4:])
        else:
            path = R.path(*src)
        rows = read_tsv(path, header=False)
        if not rows:
            continue
        if name == "Software versions":
            header, body = ["process", "tool", "version"], rows
        else:
            header, body = rows[0], rows[1:]
        wb.add_table(name, header, body)
        contents.append([name, en, fr])
    wb.add_cover("About", "30S footprints: supplementary tables",
                 "30s-footprint-pipeline · E. coli 30S and 70S footprints (Sharma & Anand 2019, GSE122870) · %s" % run_date,
                 [(["Sheet", "Content", "Contenu"], contents),
                  (["Note", "", ""], [["n = 1", "One library per fraction and genotype: p-values describe these libraries, not biological variation.",
                                       "Une banque par fraction et génotype : les p décrivent ces banques, pas la variation biologique."],
                                      ["Positions", "Offsets from the first base of the start codon (0); negative upstream.",
                                       "Positions par rapport à la première base du codon d'initiation (0) ; négatives en amont."]])])
    wb.save(out_path)
    return contents


# ---------------------------------------------------------------- HTML pieces

def b64(path):
    with open(path, "rb") as f:
        return base64.b64encode(f.read()).decode("ascii")


def caption(figdir, fid):
    p = os.path.join(figdir, fid + ".caption.txt")
    if not os.path.isfile(p):
        return ""
    with open(p, encoding="utf-8") as f:
        text = " ".join(f.read().split())
    return html.escape(text)


def figure_html(figdir, fid, main):
    png = os.path.join(figdir, fid + ".png")
    if not os.path.isfile(png):
        return ""
    en, fr = FIG_TITLES.get(fid, (fid, fid))
    cap = caption(figdir, fid)
    label = fid.split("_")[0]
    img = '<img src="data:image/png;base64,%s" alt="%s" loading="lazy" data-zoom>' % (b64(png), html.escape(en))
    if main:
        return ('<figure class="main-fig" id="fig-%s"><div class="fig-frame">%s</div>'
                '<figcaption><b class="fig-id">%s</b> %s<details><summary>%s</summary><p class="cap">%s</p></details>'
                '</figcaption></figure>' % (label, img, label, t(en, fr), t("Full caption", "Légende complète"), cap))
    return ('<figure class="slide" data-id="%s"><div class="fig-frame">%s</div>'
            '<figcaption><b class="fig-id">%s</b> %s<details><summary>%s</summary><p class="cap">%s</p></details>'
            '</figcaption></figure>' % (label, img, label, t(en, fr), t("Full caption", "Légende complète"), cap))


def carousel_html(figdir, ids):
    slides = [(fid, figure_html(figdir, fid, False)) for fid in ids]
    slides = [(fid, s) for fid, s in slides if s]
    if not slides:
        return ""
    thumbs = "".join('<button class="thumb" type="button" data-i="%d"><img alt=""><span>%s</span></button>'
                     % (i, fid.split("_")[0]) for i, (fid, _) in enumerate(slides))
    return ('<div class="carousel"><div class="slides">%s</div>'
            '<div class="car-nav"><button class="prev" type="button" aria-label="previous">‹</button>'
            '<div class="thumbs">%s</div><button class="next" type="button" aria-label="next">›</button></div></div>'
            % ("".join(s for _, s in slides), thumbs))


def robustness_rows(M):
    keep = []
    for (src, key, metric), r in M["seeds"].items():
        if not metric.startswith("mann_whitney_p_") or not key.startswith("WT:"):
            continue
        parts = key.split(":")
        if len(parts) != 3 or parts[2] not in ("uRBS_fdr",):
            continue
        keep.append((src, parts[1], metric.replace("mann_whitney_p_", ""), r))
    order = {"usd_summary": 0, "access_summary": 1}
    keep.sort(key=lambda x: (order.get(x[0], 9), x[1], x[2]))
    step = {"usd_summary": "16", "access_summary": "17"}
    rows = []
    for src, region, measure, r in keep:
        n = r.get("seeds_p_le_0.05")
        n_i = int(n) if n and n != "NA" else 0
        cls = "hold" if n_i >= 8 else ("some" if n_i >= 3 else "none")
        rows.append('<tr><td>%s</td><td>%s</td><td><code>%s</code></td><td>%s</td><td>%s</td><td>%s – %s</td>'
                    '<td><span class="seeds %s">%s / %s</span></td></tr>'
                    % (step.get(src, ""), region, measure, fmt_p(num(r["seed_1"])), fmt_p(num(r["median"])),
                       fmt_p(num(r["min"])), fmt_p(num(r["max"])), cls, n, r["seeds"]))
    return "".join(rows)


READING = {
    "solid": t("solid", "solide"),
    "fragile": t("fragile", "fragile"),
    "control": t("control", "contrôle"),
    "no": t("not supported", "non conforté"),
    "nopower": t("no power", "sans puissance"),
}


def sturdiness_rows(M):
    """One row per result: effect, n, p, draws, composition control and a reading.

    The reading follows fixed rules (see the intro of the section): solid when it
    holds in every draw and its p is far from 0.05; fragile when p is near 0.05,
    n is about 10, or it holds in only some draws; control when the result is
    expected and shows that the method works."""
    S = M["seeds"]

    def v(src, key, metric, col="seed_1"):
        r = S.get((src, key, metric))
        return num(r[col]) if r else None

    def draws(src, key, metric):
        r = S.get((src, key, metric))
        if not r:
            return "NA"
        lo, hi = num(r["min"]), num(r["max"])
        if lo is not None and lo == hi:
            return t("same in all draws", "identique à chaque tirage")
        return "%s / %s" % (r.get("seeds_p_le_0.05", "NA"), r["seeds"])

    def pp(src, key, metric):
        a, m = v(src, key, metric), v(src, key, metric, "median")
        if a is None:
            return "NA"
        close = m is None or abs(a - m) <= 0.15 * max(abs(a), abs(m), 1e-300)
        return fmt_p(a) if close else "%s · %s" % (fmt_p(a), fmt_p(m))

    f2 = lambda x: "NA" if x is None else ("%.2f" % x).replace("-", "−")
    f1 = lambda x: "NA" if x is None else ("%.1f" % x).replace("-", "−")
    U, A, ST = "usd_summary", "access_summary", "start_summary"
    far, pre = "WT:FarUTR:uRBS_fdr", "WT:PreStart:uRBS_fdr"
    st = "WT:between_genes:uRBS_fdr_FarUTR:no_site"
    c4 = M["c4"]
    f, o = c4.get("uRBS_fdr", {}), c4.get("site", {})
    C = M["cons"]
    ms = M["motif_seeds"].get(("WT", "uRBS_fdr", "background_gc"), {})
    rows = [
        (t("The 30S-seq rule alone", "La règle de 30S-seq seule"),
         t("uRBS of the rule against the position null (step 15)", "uRBS de la règle contre le nul de position (étape 15)"),
         t("estimated FDR %.0f %%; %s of %s pass q ≤ 0.05" % (100 * (M.get("urbs_WT_rule_fdr_position") or 0), fmt_n(M.get("urbs_WT_urbs_fdr")), fmt_n(M.get("urbs_WT_urbs"))),
           "FDR estimé %.0f %% ; %s sur %s passent q ≤ 0,05" % (100 * (M.get("urbs_WT_rule_fdr_position") or 0), fmt_n(M.get("urbs_WT_urbs_fdr")), fmt_n(M.get("urbs_WT_urbs")))),
         t("%s genes" % fmt_n(M.get("urbs_WT_genes_tested")), "%s gènes" % fmt_n(M.get("urbs_WT_genes_tested"))),
         "—", t("one run of 200 permutations", "une série de 200 permutations"), "—", "solid"),
        (t("FarUTR uRBS pair with the anti-SD", "Les uRBS FarUTR s'apparient à l'anti-SD"),
         t("median dG against background windows (step 16)", "dG médian contre les fenêtres de fond (étape 16)"),
         "%s vs %s kcal/mol" % (f1(v(U, far, "median_dG")), f1(v(U, far, "median_dG_background"))),
         "%s vs %s" % (fmt_n(v(U, far, "n")), fmt_n(v(U, far, "n_background"))),
         pp(U, far, "mann_whitney_p_dG"), draws(U, far, "mann_whitney_p_dG"),
         t("partly: dG_excess in %s (median p = %s)" % (draws(U, far, "mann_whitney_p_dG_excess"), fmt_p(v(U, far, "mann_whitney_p_dG_excess", "median"))),
           "en partie : dG_excess dans %s (p médiane = %s)" % (draws(U, far, "mann_whitney_p_dG_excess"), fmt_p(v(U, far, "mann_whitney_p_dG_excess", "median")))),
         "fragile"),
        (t("PreStart uRBS pair with the anti-SD", "Les uRBS PreStart s'apparient à l'anti-SD"),
         t("the canonical SD next to the start codon", "le SD canonique près du codon d'initiation"),
         "%s vs %s kcal/mol" % (f1(v(U, pre, "median_dG")), f1(v(U, pre, "median_dG_background"))),
         "%s vs %s" % (fmt_n(v(U, pre, "n")), fmt_n(v(U, pre, "n_background"))),
         pp(U, pre, "mann_whitney_p_dG"), draws(U, pre, "mann_whitney_p_dG"),
         t("mostly not: dG_excess in %s" % draws(U, pre, "mann_whitney_p_dG_excess"), "surtout non : dG_excess dans %s" % draws(U, pre, "mann_whitney_p_dG_excess")),
         "control"),
        (t("FarUTR uRBS are open side entrances", "Les uRBS FarUTR sont des entrées latérales ouvertes"),
         t("accessibility against background (step 17)", "accessibilité contre le fond (étape 17)"),
         t("acc %s vs %s: less open" % (f2(v(A, far, "median_acc")), f2(v(A, far, "median_acc_background"))),
           "acc %s contre %s : moins ouverts" % (f2(v(A, far, "median_acc")), f2(v(A, far, "median_acc_background")))),
         "%s vs %s" % (fmt_n(v(A, far, "n_acc")), fmt_n(v(A, far, "n_acc_background"))),
         pp(A, far, "mann_whitney_p_acc"), draws(A, far, "mann_whitney_p_acc"),
         t("no: dG_open_gc in %s (p = %s)" % (draws(A, far, "mann_whitney_p_dG_open_gc"), fmt_p(v(A, far, "mann_whitney_p_dG_open_gc"))),
           "non : dG_open_gc dans %s (p = %s)" % (draws(A, far, "mann_whitney_p_dG_open_gc"), fmt_p(v(A, far, "mann_whitney_p_dG_open_gc")))),
         "no"),
        (t("PreStart uRBS open more easily than their G+C predicts", "Les uRBS PreStart s'ouvrent plus facilement que leur G+C ne le prédit"),
         t("dG_open_gc against background (step 17)", "dG_open_gc contre le fond (étape 17)"),
         "%s vs %s kcal/mol" % (f2(v(A, pre, "median_dG_open_gc")), f2(v(A, pre, "median_dG_open_gc_background"))),
         "%s vs %s" % (fmt_n(v(A, pre, "n_dG_open_gc")), fmt_n(v(A, pre, "n_dG_open_gc_background"))),
         pp(A, pre, "mann_whitney_p_dG_open_gc"), draws(A, pre, "mann_whitney_p_dG_open_gc"),
         t("yes: the measure is corrected for G+C", "oui : la mesure est corrigée du G+C"), "fragile"),
        (t("The main door of uRBS genes is jammed", "La porte principale des gènes à uRBS est coincée"),
         t("start region dG_open_gc, genes with a FarUTR uRBS_fdr against genes without sites (step 17b)",
           "dG_open_gc de la région d'initiation, gènes avec un uRBS_fdr FarUTR contre gènes sans site (étape 17b)"),
         "%s vs %s kcal/mol" % (f2(v(ST, st, "median_dG_open_gc_start")), f2(v(ST, st, "median_dG_open_gc_start_reference"))),
         "%s vs %s" % (fmt_n(v(ST, st, "n_dG_open_gc_start")), fmt_n(v(ST, st, "n_dG_open_gc_start_reference"))),
         pp(ST, st, "mann_whitney_p_dG_open_gc_start"), draws(ST, st, "mann_whitney_p_dG_open_gc_start"),
         t("yes: the measure is corrected for G+C", "oui : la mesure est corrigée du G+C"), "fragile"),
        (t("Found again by 30S-seq", "Retrouvés par 30S-seq"),
         t("WT FarUTR sites on a 30S-seq uRBS, uRBS_fdr against other sites (C4)", "sites FarUTR du WT sur un uRBS de 30S-seq, uRBS_fdr contre les autres sites (C4)"),
         "%s/%s vs %s/%s" % (f.get("on_30Sseq_uRBS", "NA"), f.get("sites", "NA"), o.get("on_30Sseq_uRBS", "NA"), o.get("sites", "NA")),
         "%s vs %s" % (f.get("sites", "NA"), o.get("sites", "NA")),
         fmt_p(num(f.get("fisher_p_vs_other_sites"))), t("no random draw", "pas de tirage"), "—", "fragile"),
        (t("The mutants lose uRBS", "Les mutants perdent des uRBS"),
         t("uRBS_fdr of the wild type drawn down to each mutant's depth (step 15b)", "uRBS_fdr du sauvage réduit à la profondeur de chaque mutant (étape 15b)"),
         "ΔrbfA: %s (%s–%s) vs %s · ΔksgA: %s (%s–%s) vs %s" % (
             fmt_n(M.get("rare_rbfA")), *(fmt_n(x) for x in (M.get("rare_range_rbfA") or (None, None))), fmt_n(M.get("urbs_rbfA_urbs_fdr")),
             fmt_n(M.get("rare_ksgA")), *(fmt_n(x) for x in (M.get("rare_range_ksgA") or (None, None))), fmt_n(M.get("urbs_ksgA_urbs_fdr"))),
         t("1 library each", "1 banque chacun"),
         "—", t("every draw above the mutant", "chaque tirage au-dessus du mutant"), "—", "solid"),
        (t("An SD-like motif in the FarUTR uRBS (de novo)", "Un motif de type SD dans les uRBS FarUTR (de novo)"),
         t("STREME against G+C-matched background (step 18)", "STREME contre un fond apparié en G+C (étape 18)"),
         t("SD-like motif in %s of %s draws (any significant motif: %s)" % (ms.get("seeds_sd_like", "NA"), ms.get("seeds", "NA"), ms.get("seeds_significant", "NA")),
           "motif de type SD dans %s tirages sur %s (un motif significatif : %s)" % (ms.get("seeds_sd_like", "NA"), ms.get("seeds", "NA"), ms.get("seeds_significant", "NA"))),
         fmt_n(v(U, far, "n")), "—", t("see effect", "voir l'effet"),
         t("matched for G+C", "apparié en G+C"), "no"),
        (t("The uSD keeps its position more than other motifs", "L'uSD garde sa position plus que les autres motifs"),
         t("observed / expected conservation in 11 Enterobacterales (step 19)", "conservation observée / attendue dans 11 Enterobacterales (étape 19)"),
         "%.1f× vs %.1f×" % (C.get(("WT", "4", "uSD", "gradient", "obs_exp")) or 0, C.get(("WT", "4", "other_all", "gradient", "obs_exp")) or 0),
         "%s vs %s" % (fmt_n(C.get(("WT", "4", "uSD", "gradient", "motifs"))), fmt_n(C.get(("WT", "4", "other_all", "gradient", "motifs")))),
         fmt_p(C.get(("WT", "4", "uSD|other_all", "gradient", "mann_whitney_p_excess"))), t("no random draw", "pas de tirage"), "—", "nopower"),
    ]
    return "".join(
        '<tr><td><b>%s</b><span class="sub">%s</span></td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td>'
        '<td><span class="reading %s">%s</span></td></tr>' % (res, cmp_, eff, n_, p_, dr, gc, rd, READING[rd])
        for res, cmp_, eff, n_, p_, dr, gc, rd in rows)


def _site_map(utr, sites, cand, ref):
    """5′ region of one gene: other sites (grey), the candidate (olive), 30S-seq uRBS (rust)."""
    lo = -max([utr or 0, -cand[0]] + [-s for s, _ in sites + ref])
    hi = 30
    W, x0 = 300, 6
    X = lambda p: x0 + (p - lo) * W / (hi - lo)
    b = ['<line x1="%.1f" y1="26" x2="%.1f" y2="26" class="rna" stroke-width="2.5"/>' % (X(lo), X(hi)),
         '<rect x="%.1f" y="20" width="%.1f" height="12" rx="2" class="aug"/>' % (X(0), max(X(3) - X(0), 3))]
    for s, e in sites:
        b.append('<rect x="%.1f" y="30" width="%.1f" height="7" rx="1.5" class="oth"/>' % (X(s), max(X(e) - X(s), 2)))
    for s, e in ref:
        b.append('<rect x="%.1f" y="9" width="%.1f" height="7" rx="1.5" class="ref"/>' % (X(s), max(X(e) - X(s), 2)))
    b.append('<rect x="%.1f" y="28" width="%.1f" height="10" rx="2" class="cand"/>' % (X(cand[0]), max(X(cand[1]) - X(cand[0]), 2)))
    b.append('<text x="%.1f" y="52" class="mut" font-size="10">%d</text>' % (X(lo), lo))
    b.append('<text x="%.1f" y="52" class="mut" font-size="10" text-anchor="middle">0</text>' % X(0))
    return '<svg class="cx smap" viewBox="0 0 312 56" %s>%s</svg>' % (concepts.FONT, "".join(b))


def top_cards(M):
    """Cards for the wild-type FarUTR uRBS_fdr: the main candidates."""
    top = [r for r in M["cand"] if r.get("genotype") == "WT" and r.get("region") == "FarUTR" and r.get("uRBS_fdr") == "yes"][:10]
    if not top:
        return ""
    sites, utrs = {}, {}
    for r in M["urbs_sites"]:
        if r.get("genotype") == "WT":
            sites.setdefault(r["locus_tag"], []).append((int(r["site_start"]), int(r["site_end"])))
            utrs[r["locus_tag"]] = num(r.get("utr_length"))
    ref, onref = {}, set()
    for r in M["c4_matches"]:
        if num(r.get("s5")) is not None:
            ref.setdefault(r["gene"], []).append((int(num(r["s5"])), int(num(r["s3"]))))
            if r.get("fate") == "uRBS_fdr":
                onref.add(r["gene"])
    out = []
    sg = lambda x: ("%+.2f" % num(x)).replace("-", "−") if num(x) is not None else "NA"
    for r in top:
        lt, gene = r["locus_tag"], r["gene"]
        s, e = int(r["site_start"]), int(r["site_end"])
        others = [x for x in sites.get(lt, []) if x != (s, e)]
        utr = int(utrs.get(lt) or -s)
        smap = _site_map(utr, others, (s, e), ref.get(gene, []))
        u = M["usd_sites"].get("WT_%s_%d" % (lt, s))
        seq = ""
        if u and u.get("sequence"):
            sq = u["sequence"]
            a, b_ = num(u.get("pair_start")), num(u.get("pair_end"))
            if a is not None and b_ is not None:
                i, j = int(a) - s, int(b_) - s + 1
                seq = "%s<mark>%s</mark>%s" % (sq[:max(i, 0)], sq[max(i, 0):j], sq[j:])
            else:
                seq = sq
            seq = '<p class="seq"><span class="mut">5′</span> %s <span class="mut">3′</span></p>' % seq
        badge = ('<span class="badge ok">%s</span>' % t("also a 30S-seq uRBS", "aussi un uRBS de 30S-seq")) if gene in onref else \
                ('<span class="badge">%s</span>' % t("not a 30S-seq uRBS", "pas un uRBS de 30S-seq"))
        sd = r.get("sd_motif") or "-"
        cls_fr = {"strong": "fort", "mild": "moyen", "weak": "faible"}.get(r.get("sd_class", ""), r.get("sd_class", ""))
        sd_txt = t("none", "aucun") if sd == "-" else "<code>%s</code> (%s)" % (sd, t(r.get("sd_class", ""), cls_fr))
        cons = ("%s / %s" % (r.get("usd_conserved"), r.get("usd_genomes"))) if r.get("usd_genomes") not in (None, "", "NA") else "NA"
        kv = [
            (t("Site · 5′ UTR", "Site · 5′ UTR"), "%d … %d · %d nt" % (s, e, utr)),
            (t("30S reads · 30S/70S", "Lectures 30S · 30S/70S"), "%s · %s" % (fmt_n(num(r["reads_30S"])), r["ratio_30S_70S"])),
            (t("site / Start · q", "site / Start · q"), "%s · %s" % (r["ratio_site_start"], fmt_p(num(r["q_position"])))),
            (t("SD-like motif", "Motif SD"), sd_txt),
            (t("dG · dG_excess", "dG · dG_excess"), "%s · %s" % (sg(r["dG"]), sg(r["dG_excess"]))),
            (t("acc · start region", "acc · région d'initiation"), "%.2f · %s" % (num(r["acc"]) or 0, sg(r["start_dG_open_gc"]))),
            (t("uSD kept (genomes)", "uSD gardé (génomes)"), cons),
            (t("in ΔksgA · ΔrbfA", "chez ΔksgA · ΔrbfA"), "%s · %s" % (sg(r["ksgA_log2_site_window"]), sg(r["rbfA_log2_site_window"]))),
        ]
        bars = "".join('<div class="pc"><span>%s</span><span class="pbar" style="width:%dpx"></span><b>%s</b></div>'
                       % (lab, round(60 * (num(r[k]) or 0)), "%.2f" % num(r[k]) if num(r[k]) is not None else "NA")
                       for lab, k in ((t("strength", "force"), "pct_strength"), (t("anti-SD", "anti-SD"), "pct_usd"),
                                      (t("access", "accès"), "pct_access"), (t("conservation", "conservation"), "pct_conservation"),
                                      (t("score", "score"), "score")))
        out.append('<article class="ccard"><header><span class="rk">%s</span><h3><i>%s</i></h3><span class="lt">%s</span>%s</header>'
                   '%s%s<dl>%s</dl><div class="pcs">%s</div></article>'
                   % (r["rank"], html.escape(gene), lt, badge, smap, seq,
                      "".join("<dt>%s</dt><dd>%s</dd>" % kv_ for kv_ in kv), bars))
    legend = ('<div class="smap-legend"><span class="k cand"></span>%s<span class="k oth"></span>%s'
              '<span class="k ref"></span>%s<span class="k aug"></span>%s<mark>&nbsp;ACG&nbsp;</mark>%s</div>'
              % (t("this uRBS", "cet uRBS"), t("other 30S sites of the gene", "autres sites 30S du gène"),
                 t("30S-seq uRBS (Jagodnik et al. 2025)", "uRBS de 30S-seq (Jagodnik et al. 2025)"),
                 t("start codon", "codon d'initiation"), t("bases paired with the anti-SD", "bases appariées à l'anti-SD")))
    return ('<h3 class="serif">%s</h3><p class="intro">%s</p>%s<div class="ccards">%s</div>'
            % (t("The ten wild-type FarUTR uRBS that pass the FDR", "Les dix uRBS FarUTR du type sauvage qui passent le FDR"),
               t("The main candidates, in the order of step 20. Positions from the first base of the start codon. dG and dG_excess: anti-SD pairing (step 16, kcal/mol); "
                 "acc: how open the site is; start region: its dG_open_gc (step 17b, positive = harder to open than its G+C predicts); uSD kept: genomes where the motif keeps its position (step 19); "
                 "in the mutants: log2 of site / rest of the start window, mutant over wild type (step 15b). The full table follows.",
                 "Les principaux candidats, dans l'ordre de l'étape 20. Positions depuis la première base du codon d'initiation. dG et dG_excess : appariement à l'anti-SD (étape 16, kcal/mol) ; "
                 "acc : à quel point le site est ouvert ; région d'initiation : son dG_open_gc (étape 17b, positif = plus difficile à ouvrir que son G+C ne le prédit) ; uSD gardé : génomes où le motif garde sa position (étape 19) ; "
                 "chez les mutants : log2 de site / reste de la fenêtre de départ, mutant sur sauvage (étape 15b). Le tableau complet suit."),
               legend, "".join(out)))


def concept_html(M, sid):
    T = t
    if sid == "where":
        return '<div class="concepts">%s%s</div>' % (
            concepts.figure("footprints", concepts.footprints(), "What a read is", "Ce qu'est une lecture",
                            "A ribosome protects the stretch of mRNA it covers from the nuclease; that piece is the read. 30S footprints are short, 70S ones longer (A1).",
                            "Un ribosome protège de la nucléase le bout d'ARNm qu'il couvre ; ce morceau est la lecture. Les empreintes 30S sont courtes, les 70S plus longues (A1).", T),
            concepts.figure("regions", concepts.regions(), "Regions of a 5′ UTR", "Régions d'une 5′ UTR",
                            "Each read goes to a region by its ends, as in 30S-seq. The 5′ region tested starts at the confirmed TSS.",
                            "Chaque lecture va dans une région selon ses extrémités, comme dans 30S-seq. La région 5′ testée part du TSS confirmé.", T))
    if sid == "urbs":
        lo, hi = M.get("rare_range_ksgA") or (None, None)
        return '<div class="concepts">%s%s</div>' % (
            concepts.figure("calling", concepts.calling(), "How a uRBS is called", "Comment un uRBS est appelé",
                            "The 30S-seq rule, then each site against the same reads shuffled within its own gene (step 15).",
                            "La règle de 30S-seq, puis chaque site contre les mêmes lectures mélangées dans son propre gène (étape 15).", T),
            concepts.figure("depth", concepts.rarefaction(M.get("rare_rbfA"), M.get("rare_range_rbfA"), M.get("urbs_rbfA_urbs_fdr")),
                            "Comparing at equal depth", "Comparer à profondeur égale",
                            "Values of this run. At ΔksgA depth the wild type gives %s (%s–%s) uRBS_fdr against %s in ΔksgA." % (fmt_n(M.get("rare_ksgA")), fmt_n(lo), fmt_n(hi), fmt_n(M.get("urbs_ksgA_urbs_fdr"))),
                            "Valeurs de cette analyse. À la profondeur de ΔksgA, le type sauvage donne %s (%s–%s) uRBS_fdr contre %s chez ΔksgA." % (fmt_n(M.get("rare_ksgA")), fmt_n(lo), fmt_n(hi), fmt_n(M.get("urbs_ksgA_urbs_fdr"))), T))
    if sid == "access":
        return '<div class="concepts">%s</div>' % concepts.figure(
            "structure", concepts.structure(), "Accessibility and its controls", "L'accessibilité et ses contrôles",
            "Step 17 for each site and background window; step 17b for the start region of every tested gene.",
            "Étape 17 pour chaque site et fenêtre de fond ; étape 17b pour la région d'initiation de chaque gène testé.", T)
    if sid == "conservation":
        return '<div class="concepts">%s</div>' % concepts.figure(
            "conservation", concepts.conservation(), "Is the uSD kept at the same distance?", "L'uSD est-il gardé à la même distance ?",
            "Illustrative genomes and motifs; the panel has 11 Enterobacterales, with Synechocystis as a distant contrast (step 19).",
            "Génomes et motifs d'exemple ; le panel compte 11 Enterobacterales, avec Synechocystis comme contraste éloigné (étape 19).", T)
    if sid == "candidates":
        ex = next((r for r in M["cand"] if r.get("genotype") == "WT" and r.get("region") == "FarUTR"), None)
        exd = {k: num(ex.get(k)) for k in ("pct_strength", "pct_usd", "pct_access", "pct_conservation", "score")} if ex else {}
        if ex:
            exd["gene"] = ex.get("gene", "")
        return '<div class="concepts">%s</div>' % concepts.figure(
            "score", concepts.score(exd), "How the candidates are ranked", "Comment les candidats sont classés",
            "Step 20. The example is the first wild-type FarUTR candidate, with its percentiles in this run; the grey dots are illustrative.",
            "Étape 20. L'exemple est le premier candidat FarUTR du type sauvage, avec ses percentiles dans cette analyse ; les points gris sont d'exemple.", T)
    if sid == "usd":
        return '<div class="concepts">%s</div>' % concepts.figure(
            "pairing", concepts.pairing(), "Anti-SD pairing and its control", "L'appariement anti-SD et son contrôle",
            "Step 16: each site against the 3′ end of the 16S rRNA, and against shuffled copies of itself.",
            "Étape 16 : chaque site contre l'extrémité 3′ de l'ARNr 16S, et contre des copies mélangées de lui-même.", T)
    return ""


def versions_rows(R):
    rows = read_tsv(R.path("pipeline_info", "software_versions.tsv"), header=False) or []
    tools = {}
    for r in rows:
        if len(r) >= 3:
            tools.setdefault((r[1], r[2]), []).append(r[0])
    return "".join("<tr><td>%s</td><td>%s</td><td>%s</td></tr>" % (html.escape(k[0]), html.escape(k[1]),
                                                                  html.escape(", ".join(sorted(set(v)))))
                   for k, v in sorted(tools.items()))


REPO_URL = "https://github.com/AntonioPuriel/30s-footprint-pipeline"
# References cited in the report text, linked to their DOI
JAGODNIK_2025 = '<a href="https://doi.org/10.1101/2025.04.04.647229">Jagodnik et al. 2025</a>'
SHARMA_2019 = '<a href="https://doi.org/10.1093/nar/gkz825">Sharma &amp; Anand 2019</a>'
SHINE_1974 = '<a href="https://doi.org/10.1073/pnas.71.4.1342">Shine &amp; Dalgarno 1974</a>'
DESMIT_2003 = '<a href="https://doi.org/10.1016/S0022-2836(03)00809-X">de Smit &amp; van Duin 2003</a>'
DOI = "10.5281/zenodo.24780690"  # concept DOI: every version, the one to cite
DOI_LINK = '<a href="https://doi.org/%s">%s</a>' % (DOI, DOI)


def pipeline_link(info):
    """'AntonioPuriel/30s-footprint-pipeline 0.1.0dev' with the repository name linked to GitHub."""
    name, _, version = info.get("pipeline", "30s-footprint-pipeline").partition(" ")
    out = '<a href="%s">%s</a>' % (REPO_URL, html.escape(name))
    return out + (" " + html.escape(version) if version else "")


def run_info(R):
    p = R.path("run_info.txt")
    info = {}
    if os.path.isfile(p):
        for line in open(p, encoding="utf-8"):
            m = re.match(r"^(pipeline|nextflow|completed)\s*:\s*(.+)$", line.strip())
            if m:
                info[m.group(1)] = m.group(2)
    return info


CAND_COLS = ["genotype", "region", "rank", "gene", "locus_tag", "site_start", "site_end", "uRBS_fdr", "q_position",
             "reads_30S", "ratio_30S_70S", "sd_motif", "sd_class", "dG_excess", "acc", "dG_total", "start_dG_open_gc",
             "usd_conserved", "usd_genomes", "usd_excess", "pct_strength", "pct_usd", "pct_access", "pct_conservation", "score"]


# ---------------------------------------------------------------- page

CSS = r"""
:root{--bg:#f3f5ef;--surface:#ffffff;--fg:#1d2419;--muted:#5d6757;--line:#d8ddcd;--accent:#5b6e2c;--accent-soft:#e6ebd6;--rust:#a3552f;--rust-soft:#f6e6dc;--lab:#7a7f86;--lab-soft:#eceef0}
:root{color-scheme:light}
:root[data-theme="dark"]{color-scheme:dark;--bg:#141812;--surface:#1c2119;--fg:#e8ecdf;--muted:#9aa58f;--line:#323b2b;--accent:#b5c97a;--accent-soft:#2a3320;--rust:#e09068;--rust-soft:#3a271d;--lab:#a3a9b0;--lab-soft:#2a2e31}
*{box-sizing:border-box}
html{scroll-behavior:smooth}
body{margin:0;background:var(--bg);color:var(--fg);font:16px/1.6 "IBM Plex Sans",system-ui,sans-serif}
html.lang-en .fr,html.lang-fr .en{display:none}
h1,h2,h3,.serif{font-family:Literata,Georgia,serif;font-weight:500;line-height:1.25}
a{color:var(--accent)}
code{font-size:.85em;background:var(--accent-soft);padding:.05em .35em;border-radius:4px}
header.top{position:sticky;top:0;z-index:20;background:color-mix(in srgb,var(--bg) 92%,transparent);backdrop-filter:blur(6px);border-bottom:1px solid var(--line)}
.bar{max-width:1180px;margin:0 auto;padding:.6rem 1.25rem;display:flex;gap:1rem;align-items:center}
.brand{font-family:Literata,serif;font-weight:500;white-space:nowrap}
nav.toc{display:flex;gap:.9rem;flex:1;font-size:.85rem;align-items:center}
nav.toc a,.menu summary{color:var(--muted);text-decoration:none;white-space:nowrap}
nav.toc a:hover,.menu summary:hover,nav.toc a.active,.menu.active>summary{color:var(--fg)}
nav.toc a.active,.menu.active>summary{text-decoration:underline;text-decoration-color:var(--accent);text-underline-offset:.3em;text-decoration-thickness:2px}
.menu{position:relative}
.menu summary{list-style:none;cursor:pointer}
.menu summary::-webkit-details-marker{display:none}
.menu.figs summary::after{content:" ▾";font-size:.75em}
.menu-list{position:absolute;top:1.9rem;left:-.6rem;z-index:30;display:flex;flex-direction:column;min-width:17rem;background:var(--surface);border:1px solid var(--line);border-radius:12px;padding:.35rem;box-shadow:0 10px 30px #0000002a}
.menu-list a{color:var(--fg);text-decoration:none;padding:.4rem .7rem;border-radius:8px;font-size:.88rem;white-space:nowrap}
.menu-list a:hover,.menu-list a.active{background:var(--accent-soft)}
.menu-all{display:none;flex:1;font-size:.9rem}
.menu-all .menu-list{left:0}
.lang,.theme{display:flex;border:1px solid var(--line);border-radius:999px;overflow:hidden}
.lang button,.theme button{border:0;background:transparent;color:var(--muted);font:600 .8rem "IBM Plex Sans",sans-serif;padding:.3rem .75rem;cursor:pointer}
.lang button[aria-pressed=true],.theme button[aria-pressed=true]{background:var(--accent);color:var(--surface)}
main{max-width:1180px;margin:0 auto;padding:0 1.25rem 4rem}
section{padding-top:3.5rem;scroll-margin-top:3.5rem}
.hero{padding:4rem 0 1rem;display:grid;grid-template-columns:minmax(0,1fr) minmax(0,400px);gap:0 2.5rem;align-items:center}
.hero>.abstract{grid-column:1/-1}
@media (max-width:900px){.hero{grid-template-columns:1fr}.hero-art{display:none}}
.hero .kicker{color:var(--rust);font-weight:600;letter-spacing:.06em;text-transform:uppercase;font-size:.78rem}
.hero h1{font-size:clamp(2rem,4.2vw,3.1rem);margin:.4rem 0 1rem;max-width:22ch}
.hero .lede{font-size:1.15rem;max-width:62ch;color:var(--fg)}
.hero .meta{color:var(--muted);font-size:.9rem;margin-top:1rem}
.section-head{display:flex;align-items:baseline;gap:.8rem;border-bottom:1px solid var(--line);padding-bottom:.5rem;margin-bottom:1rem}
.section-head .num{font-family:Literata,serif;color:var(--rust);font-size:1rem}
.section-head h2{margin:0;font-size:1.7rem}
.intro{color:var(--muted);max-width:75ch;margin:0 0 1.5rem}
.cards{display:grid;grid-template-columns:repeat(auto-fill,minmax(320px,1fr));gap:1rem}
.card{background:var(--surface);border:1px solid var(--line);border-radius:14px;padding:1.1rem 1.2rem;display:flex;flex-direction:column;gap:.5rem}
.card h3{margin:0;font-size:1.15rem}
.card p{margin:0;font-size:.93rem;color:var(--muted)}
.card a.fig-link{font-size:.82rem;margin-top:auto}
.verdict{align-self:flex-start;font-size:.72rem;font-weight:600;letter-spacing:.04em;text-transform:uppercase;border-radius:999px;padding:.15rem .6rem}
.verdict.yes{background:var(--accent-soft);color:var(--accent)}
.verdict.partial{background:var(--rust-soft);color:var(--rust)}
.verdict.no{background:var(--lab-soft);color:var(--lab)}
.legend-status{display:flex;flex-wrap:wrap;gap:1rem;font-size:.82rem;color:var(--muted);margin-bottom:1rem}
.legend-status>span::before{content:"";display:inline-block;width:.7rem;height:.7rem;border-radius:3px;margin-right:.35rem;vertical-align:-.05rem;background:var(--c)}
.steps{display:grid;grid-template-columns:repeat(auto-fill,minmax(260px,1fr));gap:.75rem}
.step{background:var(--surface);border:1px solid var(--line);border-left:5px solid var(--c);border-radius:10px}
.step summary{list-style:none;cursor:pointer;padding:.8rem 1rem;display:flex;gap:.7rem;align-items:baseline}
.step summary::-webkit-details-marker{display:none}
.step .sn{font-family:Literata,serif;color:var(--c);font-weight:500;min-width:2.6rem}
.step .st{font-weight:600}
.step .tag{display:block;font-size:.72rem;color:var(--muted);font-weight:400}
.step[open]{grid-column:1/-1}
.step .body{padding:0 1rem 1rem 4.3rem;display:grid;grid-template-columns:1fr 1fr 1fr;gap:1.2rem;font-size:.92rem}
.step .body h4{margin:0 0 .2rem;font:600 .72rem "IBM Plex Sans",sans-serif;letter-spacing:.06em;text-transform:uppercase;color:var(--muted)}
.step .body p{margin:0}
.analogy{font-family:Literata,serif;font-style:italic;background:var(--rust-soft);border-radius:8px;padding:.6rem .8rem}
.c-same{--c:var(--lab)}.c-adjusted{--c:#b8804a}.c-new{--c:var(--accent)}.c-added{--c:var(--rust)}
.main-fig{margin:0 auto 2rem;max-width:800px;box-sizing:border-box;background:var(--surface);border:1px solid var(--line);border-radius:14px;padding:1rem 1rem .8rem}
.fig-frame{background:#fff;border-radius:8px;display:flex;justify-content:center}
.fig-frame img{max-width:100%;height:auto;cursor:zoom-in;display:block}
.main-fig figcaption{margin-top:.7rem;font-weight:600}
.fig-id{font-family:Literata,serif;color:var(--rust);margin-right:.35rem}
.cap{font-weight:400;font-size:.85rem;color:var(--muted);margin:.4rem 0 0;max-width:110ch}
.carousel{background:var(--surface);border:1px solid var(--line);border-radius:14px;padding:1rem;margin:0 auto 2rem;max-width:800px}
.slide{display:none;margin:0}
.slide.active{display:block}
.slide .fig-frame{height:360px}
.slide .fig-frame img{max-height:360px;width:auto;object-fit:contain}
.slide figcaption{margin-top:.6rem;font-weight:600;min-height:2.6rem}
.slide details,.main-fig details{font-weight:400}
.slide summary,.main-fig summary{cursor:pointer;color:var(--accent);font-size:.82rem}
.car-nav{display:flex;align-items:center;gap:.5rem;margin-top:.6rem}
.car-nav>button{border:1px solid var(--line);background:var(--bg);color:var(--fg);border-radius:999px;width:2.1rem;height:2.1rem;font-size:1.2rem;cursor:pointer}
.thumbs{display:flex;gap:.45rem;overflow-x:auto;flex:1}
.thumb{border:2px solid transparent;border-radius:8px;background:#fff;padding:2px;cursor:pointer;position:relative;flex:0 0 auto}
.thumb img{width:92px;height:56px;object-fit:contain;display:block}
.thumb span{position:absolute;left:4px;bottom:2px;font:600 .65rem "IBM Plex Sans";color:var(--rust);background:#ffffffcc;padding:0 .2rem;border-radius:3px}
.thumb.active{border-color:var(--accent)}
.tbl-tools{display:flex;flex-wrap:wrap;gap:.6rem;margin-bottom:.7rem;align-items:center}
.tbl-tools input,.tbl-tools select{font:inherit;font-size:.9rem;padding:.35rem .6rem;border:1px solid var(--line);border-radius:8px;background:var(--surface);color:var(--fg)}
.tbl-tools label{font-size:.88rem;color:var(--muted);display:flex;gap:.3rem;align-items:center}
.count{margin-left:auto;font-size:.85rem;color:var(--muted)}
.tbl-wrap{overflow:auto;max-height:620px;border:1px solid var(--line);border-radius:12px;background:var(--surface)}
table{border-collapse:collapse;width:100%;font-size:.84rem}
th{position:sticky;top:0;background:var(--accent);color:var(--surface);text-align:left;font-weight:600;padding:.45rem .6rem;white-space:nowrap;cursor:pointer}
:root[data-theme="dark"] th{color:#141812}
td{padding:.38rem .6rem;border-bottom:1px solid var(--line);white-space:nowrap;font-variant-numeric:tabular-nums}
tbody tr.row:hover{background:var(--accent-soft);cursor:pointer}
tr.detail td{background:var(--bg);white-space:normal}
.pbar{display:inline-block;height:.5rem;border-radius:3px;background:var(--accent);vertical-align:middle;margin-right:.3rem}
.dl{display:flex;flex-wrap:wrap;gap:1.2rem;align-items:center;background:var(--surface);border:1px solid var(--line);border-radius:14px;padding:1.2rem}
.btn{display:inline-block;background:var(--accent);color:var(--surface);text-decoration:none;font-weight:600;border-radius:999px;padding:.6rem 1.2rem}
.simple td,.simple th{white-space:normal}
.simple th{cursor:default}
.seeds{font-weight:600;border-radius:999px;padding:.05rem .5rem}
.seeds.hold{background:var(--accent-soft);color:var(--accent)}.seeds.some{background:var(--rust-soft);color:var(--rust)}.seeds.none{background:var(--lab-soft);color:var(--lab)}
ul.limits li{margin-bottom:.5rem}
footer{border-top:1px solid var(--line);color:var(--muted);font-size:.82rem;padding:1.5rem 1.25rem;text-align:center}
.zoom{position:fixed;inset:0;background:#000c;display:none;align-items:center;justify-content:center;z-index:50;padding:2rem;cursor:zoom-out;opacity:0;transition:opacity .25s ease}
.zoom.on{display:flex}
.zoom.show{opacity:1}
.zoom .zc{background:#fff;border-radius:8px;max-width:100%;max-height:100%;transform-origin:center;transition:transform .25s ease}
.zoom img.zc{display:block}
.zoom div.zc{background:var(--surface);padding:1rem;box-sizing:border-box}
.zoom div.zc svg{display:block;width:100%;height:auto}
.zoom .zx{position:absolute;top:.8rem;right:1rem;border:0;background:#fff3;color:#fff;border-radius:999px;width:2.4rem;height:2.4rem;font-size:1.2rem;cursor:pointer}
.concept svg{cursor:zoom-in}
@media (prefers-reduced-motion:reduce){.zoom,.zoom .zc{transition:none}}
.qwrap{max-width:900px}
.qctx p{max-width:75ch}
.qmain{margin:1.4rem 0;padding:1rem 1.3rem;border-left:5px solid var(--accent);background:var(--accent-soft);border-radius:0 12px 12px 0;font-family:Literata,serif;font-size:1.2rem}
.qmain .k{display:block;font:600 .72rem "IBM Plex Sans",sans-serif;letter-spacing:.06em;text-transform:uppercase;color:var(--accent);margin-bottom:.3rem}
ol.qs{list-style:none;padding:0;margin:0;display:grid;gap:.6rem}
.q{display:flex;gap:.9rem;background:var(--surface);border:1px solid var(--line);border-radius:12px;padding:.8rem 1rem}
.qid{font-family:Literata,serif;color:var(--rust);font-weight:600;min-width:1.8rem}
.qq{margin:0;font-weight:600}
.qa{margin:.3rem 0 0;font-size:.92rem;color:var(--muted)}
.qa .verdict{margin-right:.3rem}
.qsteps{display:inline-block;font-size:.8rem;margin-left:.2rem}
.qout{font-size:.92rem;color:var(--muted);margin-top:1rem}
.sturdy td{vertical-align:top}
.sturdy td:first-child{min-width:15rem}
.sturdy .sub{display:block;color:var(--muted);font-size:.78rem;margin-top:.15rem}
.reading{font-weight:600;border-radius:999px;padding:.1rem .55rem;white-space:nowrap;font-size:.78rem}
.reading.solid{background:var(--accent-soft);color:var(--accent)}.reading.fragile{background:var(--rust-soft);color:var(--rust)}
.reading.control,.reading.no,.reading.nopower{background:var(--lab-soft);color:var(--lab)}
.reading.control{border:1px dashed var(--lab)}
details.more{margin-top:1.2rem}
details.more>summary{cursor:pointer;color:var(--accent);font-weight:600;margin-bottom:.6rem}
.ccards{display:grid;grid-template-columns:repeat(auto-fill,minmax(330px,1fr));gap:1rem;margin-bottom:2.2rem}
.ccard{background:var(--surface);border:1px solid var(--line);border-radius:14px;padding:1rem 1.1rem;display:flex;flex-direction:column;gap:.55rem}
.ccard header{display:flex;align-items:baseline;gap:.5rem;flex-wrap:wrap}
.ccard .rk{font-family:Literata,serif;color:var(--rust);font-size:1.05rem}
.ccard h3{margin:0;font-size:1.25rem}
.ccard .lt{color:var(--muted);font-size:.82rem}
.badge{margin-left:auto;font-size:.7rem;font-weight:600;border-radius:999px;padding:.1rem .5rem;background:var(--lab-soft);color:var(--lab)}
.badge.ok{background:var(--accent-soft);color:var(--accent)}
.smap{width:100%;height:auto}
.cx .oth{fill:var(--lab);opacity:.55}.cx .ref{fill:var(--rust)}.cx .cand{fill:var(--accent)}
.seq{margin:0;font:.8rem/1.5 ui-monospace,Consolas,monospace;word-break:break-all;letter-spacing:.04em}
mark{background:var(--rust-soft);color:var(--rust);font-weight:600;border-radius:3px;padding:0 .1em}
.mut{color:var(--muted)}
.ccard dl{display:grid;grid-template-columns:auto 1fr;gap:.15rem .8rem;margin:0;font-size:.84rem}
.ccard dt{color:var(--muted)}
.ccard dd{margin:0;font-variant-numeric:tabular-nums}
.pcs{display:grid;grid-template-columns:repeat(auto-fill,minmax(140px,1fr));gap:.15rem .8rem;font-size:.78rem;color:var(--muted);border-top:1px solid var(--line);padding-top:.5rem}
.pc{display:flex;align-items:center;gap:.3rem}.pc span:first-child{min-width:5.2rem}.pc b{color:var(--fg);font-weight:600}
.smap-legend{display:flex;flex-wrap:wrap;gap:.4rem 1rem;align-items:center;font-size:.8rem;color:var(--muted);margin-bottom:.8rem}
.smap-legend .k{display:inline-block;width:1.1rem;height:.55rem;border-radius:2px;margin-right:-.6rem;vertical-align:middle}
.smap-legend .k.cand{background:var(--accent)}.smap-legend .k.oth{background:var(--lab);opacity:.55}.smap-legend .k.ref{background:var(--rust)}.smap-legend .k.aug{background:var(--accent);width:.5rem}
@media (max-width:1100px){nav.toc{display:none}.menu-all{display:block}}
@media (max-width:760px){.step .body{grid-template-columns:1fr;padding-left:1rem}.slide .fig-frame{height:auto}.theme span{display:none}}
@media (max-width:560px){.brand{display:none}.bar{gap:.5rem;padding:.5rem .8rem}.lang button,.theme button{padding:.3rem .55rem}.ccards{grid-template-columns:1fr}}
@media print{header.top,.car-nav{display:none}.slide{display:block;break-inside:avoid}}
"""

JS = r"""
(function(){
  var root=document.documentElement;
  function setLang(l){root.className='lang-'+l;root.lang=l;
    document.querySelectorAll('.lang button').forEach(function(b){b.setAttribute('aria-pressed',b.dataset.l===l)});
    var s=document.getElementById('q');if(s)s.placeholder=l==='fr'?'Chercher un gène…':'Search a gene…';
    try{localStorage.setItem('fp-lang',l)}catch(e){}}
  var saved=null;try{saved=localStorage.getItem('fp-lang')}catch(e){}
  var lq=/[?&]lang=(en|fr)/.exec(location.search);if(lq)saved=lq[1];
  if(!saved)saved=/^fr\b/i.test(navigator.language||'')?'fr':'en';
  setLang(saved==='fr'?'fr':'en');
  // menus: close on a choice or a click elsewhere; underline the section in view
  var menus=document.querySelectorAll('details.menu');
  document.addEventListener('click',function(e){menus.forEach(function(m){
    if(!m.contains(e.target)||e.target.closest('.menu-list a'))m.open=false})});
  if('IntersectionObserver' in window){
    var navl=document.querySelectorAll('header.top a[href^="#"]'),cur=null;
    var io=new IntersectionObserver(function(es){es.forEach(function(en){if(en.isIntersecting)cur=en.target.id});
      if(!cur)return;
      navl.forEach(function(a){a.classList.toggle('active',a.getAttribute('href')==='#'+cur)});
      menus.forEach(function(m){if(m.classList.contains('figs'))m.classList.toggle('active',!!m.querySelector('a[href="#'+cur+'"]'))})},
      {rootMargin:'-45% 0px -50% 0px'});
    document.querySelectorAll('main section[id]').forEach(function(s){io.observe(s)})}
  document.querySelectorAll('.lang button').forEach(function(b){b.onclick=function(){setLang(b.dataset.l)}});
  // light / dark: the saved choice, else ?theme=, else the system setting
  function setTheme(th){if(th==='dark')root.setAttribute('data-theme','dark');else root.removeAttribute('data-theme');
    document.querySelectorAll('.theme button').forEach(function(b){b.setAttribute('aria-pressed',b.dataset.t===th)});
    try{localStorage.setItem('fp-theme',th)}catch(e){}}
  var th=null;try{th=localStorage.getItem('fp-theme')}catch(e){}
  var qm=/[?&]theme=(dark|light)/.exec(location.search);if(qm)th=qm[1];
  if(!th)th=(window.matchMedia&&matchMedia('(prefers-color-scheme: dark)').matches)?'dark':'light';
  setTheme(th);
  document.querySelectorAll('.theme button').forEach(function(b){b.onclick=function(){setTheme(b.dataset.t)}});
  // carousels
  document.querySelectorAll('.carousel').forEach(function(c){
    var slides=c.querySelectorAll('.slide'),thumbs=c.querySelectorAll('.thumb'),i=0;
    function show(k){i=(k+slides.length)%slides.length;
      slides.forEach(function(s,j){s.classList.toggle('active',j===i)});
      thumbs.forEach(function(t,j){t.classList.toggle('active',j===i)})}
    thumbs.forEach(function(t,j){t.querySelector('img').src=slides[j].querySelector('img').src;t.onclick=function(){show(+t.dataset.i)}});
    c.querySelector('.prev').onclick=function(){show(i-1)};
    c.querySelector('.next').onclick=function(){show(i+1)};
    slides.forEach(function(s,j){s._show=function(){show(j)}});
    show(0)});
  // links to a figure that sits in a carousel open its slide
  document.addEventListener('click',function(e){var a=e.target.closest('a[href^="#fig-"]');if(!a)return;
    var id=a.getAttribute('href').slice(5);if(document.getElementById('fig-'+id))return;
    var sl=document.querySelector('.slide[data-id="'+id+'"]');if(!sl)return;
    e.preventDefault();sl._show();sl.closest('.carousel').scrollIntoView({behavior:'smooth',block:'center'})});
  // zoom: the figure grows from its place; click, Esc or the cross close it
  var z=document.createElement('div');z.className='zoom';z.innerHTML='<button class="zx" type="button" aria-label="close">✕</button>';
  document.body.appendChild(z);var src=null,zc=null;
  function fit(el){var w,h;if(el.tagName==='IMG'){w=el.naturalWidth;h=el.naturalHeight}else{var v=el.viewBox.baseVal;w=v.width;h=v.height}
    var W=innerWidth*0.92,H=innerHeight*0.88,k=Math.min(W/w,H/h);return [w*k,h*k]}
  function from(r1){var r2=zc.getBoundingClientRect();
    return 'translate('+((r1.left+r1.width/2)-(r2.left+r2.width/2))+'px,'+((r1.top+r1.height/2)-(r2.top+r2.height/2))+'px) scale('+(r1.width/r2.width)+')'}
  function open(el){src=el;var sz=fit(el);
    if(el.tagName==='IMG'){zc=document.createElement('img');zc.src=el.src;zc.alt=el.alt}
    else{zc=document.createElement('div');zc.appendChild(el.cloneNode(true))}
    zc.className='zc';zc.style.width=sz[0]+'px';if(el.tagName==='IMG')zc.style.height=sz[1]+'px';
    z.appendChild(zc);z.classList.add('on');zc.style.transition='none';zc.style.transform=from(el.getBoundingClientRect());
    zc.getBoundingClientRect();zc.style.transition='';requestAnimationFrame(function(){z.classList.add('show');zc.style.transform='none'})}
  function close(){if(!zc)return;var c=zc;zc=null;c.style.transform=(function(){zc=c;var f=from(src.getBoundingClientRect());zc=null;return f})();
    z.classList.remove('show');setTimeout(function(){z.classList.remove('on');c.remove()},260)}
  document.addEventListener('click',function(e){
    var el=e.target.closest('img[data-zoom]')||e.target.closest('.concept svg');
    if(el&&!e.target.closest('.zoom')){open(el)}else if(e.target.closest('.zoom')){close()}});
  document.addEventListener('keydown',function(e){if(e.key==='Escape')close()});
  // candidates
  var D=JSON.parse(document.getElementById('cand-data').textContent),cols=D.cols,rows=D.rows;
  var show=['genotype','region','rank','gene','site_start','uRBS_fdr','ratio_30S_70S','sd_motif','dG_excess','dG_total','usd_excess','score'];
  var head={genotype:['Genotype','Génotype'],region:['Region','Région'],rank:['Rank','Rang'],gene:['Gene','Gène'],
    site_start:['Site (5′)','Site (5′)'],uRBS_fdr:['FDR ≤ 5 %','FDR ≤ 5 %'],ratio_30S_70S:['30S/70S','30S/70S'],
    sd_motif:['SD-like motif','Motif SD'],dG_excess:['dG_excess','dG_excess'],dG_total:['dG_total','dG_total'],
    usd_excess:['uSD conservation','Conservation uSD'],score:['Score','Score']};
  var ix={};cols.forEach(function(c,i){ix[c]=i});
  var sortK=null,sortDir=1,tb=document.querySelector('#cand tbody');
  function lbl(k){var h=head[k]||[k,k];return '<span class="en">'+h[0]+'</span><span class="fr">'+h[1]+'</span>'}
  document.querySelector('#cand thead').innerHTML='<tr>'+show.map(function(k){return '<th data-k="'+k+'">'+lbl(k)+'</th>'}).join('')+'</tr>';
  document.querySelectorAll('#cand th').forEach(function(th){th.onclick=function(){var k=th.dataset.k;
    sortDir=(sortK===k)?-sortDir:1;sortK=k;draw()}});
  var gsel=document.getElementById('fg'),rsel=document.getElementById('fr'),q=document.getElementById('q'),fdr=document.getElementById('ffdr');
  function uniq(k){var s={};rows.forEach(function(r){s[r[ix[k]]]=1});return Object.keys(s)}
  uniq('genotype').forEach(function(g){gsel.insertAdjacentHTML('beforeend','<option>'+g+'</option>')});
  uniq('region').forEach(function(g){rsel.insertAdjacentHTML('beforeend','<option>'+g+'</option>')});
  [gsel,rsel,q,fdr].forEach(function(el){el.oninput=draw});
  function n(v){var x=parseFloat(v);return isNaN(x)?null:x}
  function bar(v){var x=n(v);return x===null?'NA':'<span class="pbar" style="width:'+Math.round(x*60)+'px"></span>'+x.toFixed(2)}
  function draw(){
    var g=gsel.value,r=rsel.value,s=q.value.trim().toLowerCase(),f=fdr.checked;
    var out=rows.filter(function(x){return (!g||x[ix.genotype]===g)&&(!r||x[ix.region]===r)&&(!f||x[ix.uRBS_fdr]==='yes')&&
      (!s||(x[ix.gene]+' '+x[ix.locus_tag]).toLowerCase().indexOf(s)>=0)});
    if(sortK){var i=ix[sortK];out.sort(function(a,b){var A=n(a[i]),B=n(b[i]);
      if(A!==null&&B!==null)return (A-B)*sortDir;return String(a[i]).localeCompare(String(b[i]))*sortDir})}
    document.getElementById('cnt').innerHTML=out.length+' / '+rows.length;
    tb.innerHTML=out.map(function(x){return '<tr class="row">'+show.map(function(k){var v=x[ix[k]];
      if(k==='gene')v='<i>'+v+'</i>';if(k==='score')v=bar(v);return '<td>'+v+'</td>'}).join('')+'</tr>'+
      '<tr class="detail" hidden><td colspan="'+show.length+'">'+
      '<b>'+x[ix.locus_tag]+'</b> · '+x[ix.site_start]+'…'+x[ix.site_end]+' · q = '+x[ix.q_position]+' · 30S reads '+x[ix.reads_30S]+
      ' · SD '+x[ix.sd_motif]+' ('+x[ix.sd_class]+') · acc '+x[ix.acc]+' · start dG_open_gc '+x[ix.start_dG_open_gc]+
      ' · uSD '+x[ix.usd_conserved]+'/'+x[ix.usd_genomes]+'<br>'+
      '<span class="en">Percentiles</span><span class="fr">Percentiles</span>: '+
      ['strength','usd','access','conservation'].map(function(p){return p+' '+bar(x[ix['pct_'+p]])}).join(' &nbsp; ')+'</td></tr>'}).join('');
    tb.querySelectorAll('tr.row').forEach(function(tr){tr.onclick=function(){var d=tr.nextSibling;d.hidden=!d.hidden}})}
  draw();
})();
"""


def font_faces():
    fd = os.path.join(HERE, "fonts")
    faces = [("IBM Plex Sans", "ibm-plex-sans-latin-400-normal.ttf", 400, "normal"),
             ("IBM Plex Sans", "ibm-plex-sans-latin-600-normal.ttf", 600, "normal"),
             ("IBM Plex Sans", "ibm-plex-sans-latin-400-italic.ttf", 400, "italic"),
             ("Literata", "literata-latin-400-normal.ttf", 400, "normal"),
             ("Literata", "literata-latin-500-normal.ttf", 500, "normal")]
    out = []
    for fam, f, w, s in faces:
        p = os.path.join(fd, f)
        if os.path.isfile(p):
            out.append('@font-face{font-family:"%s";src:url(data:font/ttf;base64,%s) format("truetype");'
                       'font-weight:%d;font-style:%s;font-display:swap}' % (fam, b64(p), w, s))
    return "".join(out)


def page(R, figdir, xlsx_path, sheets, M):
    info = run_info(R)
    run_date = (info.get("completed") or "")[:10] or date.today().isoformat()
    head = [("question", t("Question", "Question")), ("findings", t("Findings", "Résultats clés")), ("workflow", t("Workflow", "Workflow"))]
    figs = [(sid, title) for sid, title, _, _, _ in SECTIONS]
    tail = [("candidates", t("Candidates", "Candidats")), ("robustness", t("Robustness", "Robustesse")),
            ("limits", t("Limits", "Limites")), ("methods", t("Methods", "Méthodes")),
            ("supplementary", t("Supplementary", "Suppléments"))]
    links = lambda xs: "".join('<a href="#%s">%s</a>' % (a, b) for a, b in xs)
    nav = ('%s<details class="menu figs"><summary>%s</summary><div class="menu-list">%s</div></details>%s'
           % (links(head), t("Figures", "Figures"), links(figs), links(tail)))
    nav_all = ('<details class="menu menu-all"><summary>☰ %s</summary><div class="menu-list">%s</div></details>'
               % (t("Contents", "Sommaire"), links(head + figs + tail)))

    cards = "".join('<article class="card"><span class="verdict %s">%s</span><h3>%s</h3><p>%s</p>'
                    '<a class="fig-link" href="#fig-%s">%s %s →</a></article>'
                    % (v, VERDICT[v], title, text, fig, t("Figure", "Figure"), fig) for v, title, text, fig in findings(M))

    legend = "".join('<span class="c-%s">%s</span>' % (k, STATUS[k]) for k in ("same", "adjusted", "new", "added"))
    step_html = "".join(
        '<details class="step c-%s"><summary><span class="sn">%s</span><span class="st">%s<span class="tag">%s</span></span></summary>'
        '<div class="body"><div><h4>%s</h4><p>%s</p></div><div><h4>%s</h4><p class="analogy">%s</p></div>'
        '<div><h4>%s</h4><p>%s</p></div></div></details>'
        % (st, n_, title, STATUS[st], t("What it does", "Ce qu'elle fait"), what, t("Analogy", "Analogie"), an,
           t("What it showed here", "Ce qu'elle a montré ici"), res)
        for n_, st, title, what, an, res in steps(M))

    sec_html = []
    for i, (sid, title, intro, car, mains) in enumerate(SECTIONS, start=4):
        body = concept_html(M, sid) + carousel_html(figdir, car) + "".join(figure_html(figdir, f, True) for f in mains)
        if sid == "usd":
            body += motif_table(R)
        if not body.strip():
            continue
        sec_html.append('<section id="%s"><div class="section-head"><span class="num">%d</span><h2>%s</h2></div>'
                        '<p class="intro">%s</p>%s</section>' % (sid, i, title, intro, body))

    cand = M["cand"]
    cand_json = json.dumps({"cols": CAND_COLS, "rows": [[r.get(c, "") for c in CAND_COLS] for r in cand]},
                           separators=(",", ":")).replace("</", "<\\/")

    xlsx_b64 = b64(xlsx_path) if os.path.isfile(xlsx_path) else ""
    sheet_list = "".join("<tr><td>%s</td><td>%s</td></tr>" % (html.escape(n_), t(html.escape(en), html.escape(fr)))
                         for n_, en, fr in sheets)
    nsec = 4 + len(SECTIONS)

    doc = """<!DOCTYPE html>
<html lang="en" class="lang-en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>30S footprints · uRBS report</title>
<style>%(fonts)s%(css)s</style></head>
<body>
<header class="top"><div class="bar"><span class="brand">30S footprints</span><nav class="toc">%(nav)s</nav>%(nav_all)s
<div class="lang" role="group" aria-label="Language"><button type="button" data-l="en">EN</button><button type="button" data-l="fr">FR</button></div>
<div class="theme" role="group" aria-label="Theme"><button type="button" data-t="light">☀ <span class="en">Light</span><span class="fr">Clair</span></button><button type="button" data-t="dark">☾ <span class="en">Dark</span><span class="fr">Sombre</span></button></div></div></header>
<main>
<div class="hero">
<div class="hero-text">
<div class="kicker">%(kicker)s</div>
<h1>%(h1)s</h1>
<p class="lede">%(lede)s</p>
<p class="meta">%(meta)s</p>
</div>
%(hero_art)s
%(abstract)s
</div>

<section id="question"><div class="section-head"><span class="num">1</span><h2>%(q_title)s</h2></div>
%(question)s</section>

<section id="findings"><div class="section-head"><span class="num">2</span><h2>%(f_title)s</h2></div>
<p class="intro">%(f_intro)s</p><div class="cards">%(cards)s</div></section>

<section id="workflow"><div class="section-head"><span class="num">3</span><h2>%(w_title)s</h2></div>
<p class="intro">%(w_intro)s</p><div class="legend-status">%(legend)s</div><div class="steps">%(steps)s</div></section>

%(sections)s

<section id="candidates"><div class="section-head"><span class="num">%(n_cand)d</span><h2>%(c_title)s</h2></div>
%(score_fig)s%(top)s
<h3 class="serif">%(c_all)s</h3>
<p class="intro">%(c_intro)s</p>
<div class="tbl-tools"><input id="q" type="search" placeholder="Search a gene…">
<select id="fg"><option value="">%(all_g)s</option></select><select id="fr"><option value="">%(all_r)s</option></select>
<label><input id="ffdr" type="checkbox"> %(only_fdr)s</label><span class="count" id="cnt"></span></div>
<div class="tbl-wrap"><table id="cand"><thead></thead><tbody></tbody></table></div>
<script type="application/json" id="cand-data">%(cand)s</script></section>

<section id="robustness"><div class="section-head"><span class="num">%(n_rob)d</span><h2>%(r_title)s</h2></div>
<p class="intro">%(r_intro2)s</p>
<div class="tbl-wrap" style="max-height:none"><table class="simple sturdy"><thead><tr><th>%(h_result)s</th><th>%(h_effect)s</th><th>n</th><th>%(h_p)s</th><th>%(h_draws)s</th><th>%(h_gc)s</th><th>%(h_reading)s</th></tr></thead>
<tbody>%(sturdy)s</tbody></table></div>
<details class="more"><summary>%(r_more)s</summary>
<p class="intro">%(r_intro)s</p>
<div class="tbl-wrap"><table class="simple"><thead><tr><th>%(h_step)s</th><th>%(h_region)s</th><th>%(h_measure)s</th><th>%(h_seed1)s</th><th>%(h_median)s</th><th>%(h_range)s</th><th>%(h_seeds)s</th></tr></thead>
<tbody>%(rob)s</tbody></table></div></details></section>

<section id="limits"><div class="section-head"><span class="num">%(n_lim)d</span><h2>%(l_title)s</h2></div>
<ul class="limits">%(limits)s</ul></section>

<section id="methods"><div class="section-head"><span class="num">%(n_met)d</span><h2>%(m_title)s</h2></div>
<p class="intro">%(m_intro)s</p>
<div class="tbl-wrap"><table class="simple"><thead><tr><th>%(h_tool)s</th><th>Version</th><th>%(h_proc)s</th></tr></thead><tbody>%(versions)s</tbody></table></div></section>

<section id="supplementary"><div class="section-head"><span class="num">%(n_sup)d</span><h2>%(s_title)s</h2></div>
<div class="dl"><a class="btn" download="30s_footprint_supplementary.xlsx" href="data:application/vnd.openxmlformats-officedocument.spreadsheetml.sheet;base64,%(xlsx)s">%(s_btn)s</a>
<p style="margin:0;color:var(--muted)">%(s_text)s</p></div>
<div class="tbl-wrap" style="margin-top:1rem;max-height:none"><table class="simple"><thead><tr><th>%(h_sheet)s</th><th>%(h_content)s</th></tr></thead><tbody>%(sheets)s</tbody></table></div></section>
</main>
<footer>%(footer)s</footer>
<script>%(js)s</script>
</body></html>
""" % {
        "fonts": font_faces(), "css": CSS + concepts.CSS, "nav": nav, "nav_all": nav_all,
        "top": top_cards(M), "c_all": t("Every uRBS", "Tous les uRBS"),
        "score_fig": concept_html(M, "candidates"), "hero_art": concepts.hero(),
        "abstract": concepts.figure("abstract", concepts.abstract(), "The idea being tested", "L'idée mise à l'épreuve",
                                    "My proposal: some mRNAs whose start region is folded would let the 30S in through an upstream site. Each step of the workflow tests one part: section 1 lists the questions and what held.",
                                    "Ma proposition : certains ARNm dont la région d'initiation est repliée laisseraient entrer la 30S par un site en amont. Chaque étape du workflow en teste une partie : la section 1 liste les questions et ce qui a tenu.", t).replace('class="concept"', 'class="concept abstract"', 1),
        "r_intro2": t("Each result of the analysis, wild type, with its effect, its numbers, its p-value (seed 1 · median over the draws when they differ), "
                      "the draws where it holds and whether it survives the composition (G+C) control. Reading: <b>solid</b>, holds in every draw "
                      "with p far from 0.05; <b>fragile</b>, p near 0.05, about 10 sites or only some draws; <b>control</b>, an expected result that "
                      "shows the method works; <b>not supported</b>; <b>no power</b>, too few cases to tell. None of the p-values is corrected for the "
                      "several dozen tests of the report, and with one library per genotype they describe these libraries. Confidence intervals "
                      "(bootstrap over genes) are not computed yet.",
                      "Chaque résultat de l'analyse, type sauvage, avec son effet, ses effectifs, sa valeur p (graine 1 · médiane des tirages quand elles "
                      "diffèrent), les tirages où il tient et s'il résiste au contrôle de composition (G+C). Lecture : <b>solide</b>, tient à chaque tirage "
                      "avec un p loin de 0,05 ; <b>fragile</b>, p proche de 0,05, une dizaine de sites ou seulement certains tirages ; <b>contrôle</b>, un "
                      "résultat attendu qui montre que la méthode marche ; <b>non conforté</b> ; <b>sans puissance</b>, trop peu de cas pour trancher. "
                      "Aucune valeur p n'est corrigée pour les dizaines de tests du rapport, et avec une banque par génotype elles décrivent ces banques. "
                      "Les intervalles de confiance (bootstrap sur les gènes) ne sont pas encore calculés."),
        "h_result": t("Result", "Résultat"), "h_effect": t("Effect", "Effet"), "h_p": "p", "h_draws": t("Draws p ≤ 0.05", "Tirages p ≤ 0,05"),
        "h_gc": t("Beyond G+C?", "Au-delà du G+C ?"), "h_reading": t("Reading", "Lecture"), "sturdy": sturdiness_rows(M),
        "r_more": t("Every measure over the 10 draws", "Chaque mesure sur les 10 tirages"),
        "kicker": t("30S ribosome footprints · <i>E. coli</i>", "Empreintes de ribosomes 30S · <i>E. coli</i>"),
        "h1": t("Upstream 30S binding sites: what these data support",
                "Sites de fixation de la 30S en amont : ce que ces données confortent"),
        "lede": t("The 30S-seq workflow of " + JAGODNIK_2025 + ", with the additions of my proposal, applied to the public 30S and 70S footprints of " + SHARMA_2019 + ": wild type, ΔrbfA and ΔksgA. Each step says what it does, an analogy, and what it showed here.",
                  "Le workflow 30S-seq de " + JAGODNIK_2025 + ", avec les ajouts de ma proposition, appliqué aux empreintes 30S et 70S publiques de " + SHARMA_2019 + " : type sauvage, ΔrbfA et ΔksgA. Chaque étape dit ce qu'elle fait, une analogie, et ce qu'elle a montré ici."),
        "meta": t("Run of %s · %s · DOI %s · Nextflow %s · one library per fraction and genotype (n = 1)" % (run_date, pipeline_link(info), DOI_LINK, html.escape(info.get("nextflow", "?"))),
                  "Analyse du %s · %s · DOI %s · Nextflow %s · une banque par fraction et génotype (n = 1)" % (run_date, pipeline_link(info), DOI_LINK, html.escape(info.get("nextflow", "?")))),
        "q_title": t("The biological question", "La question biologique"), "question": question_html(M),
        "f_title": t("Key findings", "Résultats clés"),
        "f_intro": t("Each card says whether the result supports the proposed analysis, with the figure behind it.",
                     "Chaque carte indique si le résultat conforte l'analyse proposée, avec la figure correspondante."),
        "cards": cards,
        "w_title": t("The workflow, step by step", "Le workflow, étape par étape"),
        "w_intro": t("Steps 7 to 20, coloured by their origin. Open a step to see what it does, its analogy and what it showed with these data.",
                     "Les étapes 7 à 20, colorées selon leur origine. Ouvrez une étape pour voir ce qu'elle fait, son analogie et ce qu'elle a montré avec ces données."),
        "legend": legend, "steps": step_html, "sections": "".join(sec_html),
        "n_cand": nsec, "n_rob": nsec + 1, "n_lim": nsec + 2, "n_met": nsec + 3, "n_sup": nsec + 4,
        "c_title": t("Ranked candidates (step 20)", "Candidats classés (étape 20)"),
        "c_intro": t("Every uRBS with its evidence. Click a column to sort, a row for its details. Rank: within genotype and region, uRBS that pass the FDR first, then the score (mean percentile of strength, anti-SD pairing, accessibility and conservation). The team decides what to validate.",
                     "Chaque uRBS avec ses preuves. Cliquez sur une colonne pour trier, sur une ligne pour les détails. Rang : par génotype et région, d'abord les uRBS qui passent le FDR, puis le score (percentile moyen de force, appariement anti-SD, accessibilité et conservation). L'équipe décide quoi valider."),
        "all_g": "EN/FR".replace("EN/FR", "All genotypes · Tous"), "all_r": "All regions · Toutes",
        "only_fdr": t("FDR ≤ 5 % only", "FDR ≤ 5 % seulement"), "cand": cand_json,
        "r_title": t("How sturdy each result is", "La solidité de chaque résultat"),
        "r_intro": t("Wild-type uRBS_fdr against background in steps 16–17, over the 10 seeds: p-value of seed 1 (the tables), median and range, and the seeds with p ≤ 0.05. Green: 8 or more; rust: 3 to 7; grey: fewer.",
                     "uRBS_fdr du type sauvage contre le fond aux étapes 16–17, sur les 10 graines : p de la graine 1 (les tableaux), médiane et étendue, et les graines avec p ≤ 0,05. Vert : 8 ou plus ; rouille : 3 à 7 ; gris : moins."),
        "h_step": t("Step", "Étape"), "h_region": t("Region", "Région"), "h_measure": t("Measure", "Mesure"),
        "h_seed1": t("p, seed 1", "p, graine 1"), "h_median": t("Median p", "p médiane"), "h_range": t("Range", "Étendue"),
        "h_seeds": t("Seeds p ≤ 0.05", "Graines p ≤ 0,05"), "rob": robustness_rows(M),
        "l_title": t("Limits of these data", "Limites de ces données"),
        "limits": "".join("<li>%s</li>" % x for x in LIMITS),
        "m_title": t("Methods and versions", "Méthodes et versions"),
        "m_intro": t("The full method of each step, with its parameters, is in the README of the repository (github.com/AntonioPuriel/30s-footprint-pipeline). Tools and versions of this run:",
                     "La méthode complète de chaque étape, avec ses paramètres, est dans le README du dépôt (github.com/AntonioPuriel/30s-footprint-pipeline). Outils et versions de cette analyse :"),
        "h_tool": t("Tool", "Outil"), "h_proc": t("Processes", "Processus"), "versions": versions_rows(R),
        "s_title": t("Supplementary tables", "Tableaux supplémentaires"),
        "s_btn": t("Download the Excel workbook", "Télécharger le classeur Excel"),
        "s_text": t("Every table of the analysis, one sheet each, with a cover sheet that describes them. Figure captions in this report are in English.",
                    "Chaque tableau de l'analyse, une feuille chacun, avec une feuille de garde qui les décrit. Les légendes des figures de ce rapport sont en anglais."),
        "xlsx": xlsx_b64, "h_sheet": t("Sheet", "Feuille"), "h_content": t("Content", "Contenu"), "sheets": sheet_list,
        "footer": t("Antonio Puriel Hernández · 30s-footprint-pipeline · figures and tables generated from the run of %s" % run_date,
                    "Antonio Puriel Hernández · 30s-footprint-pipeline · figures et tableaux générés à partir de l'analyse du %s" % run_date),
        "js": JS,
    }
    return doc, run_date


def motif_table(R):
    ms = R.table("11_motifs", "motif_summary.tsv") or []
    rows = [r for r in ms if r.get("genotype") == "WT" and r.get("significant") == "yes"]
    if not rows:
        return ""
    body = "".join("<tr><td>%s</td><td>%s</td><td><code>%s</code></td><td>%s</td><td>%s</td><td>%s</td></tr>"
                   % (r["set"], r["control"], r["consensus"], r["sites"], r["evalue"],
                      t("yes", "oui") if r["sd_like"] == "yes" else "–") for r in rows)
    return ('<h3 class="serif">%s</h3><div class="tbl-wrap"><table class="simple"><thead><tr><th>%s</th><th>%s</th>'
            '<th>%s</th><th>%s</th><th>E-value</th><th>%s</th></tr></thead><tbody>%s</tbody></table></div>'
            % (t("Significant de novo motifs, wild type (step 18, seed 1)", "Motifs de novo significatifs, type sauvage (étape 18, graine 1)"),
               t("Set", "Ensemble"), t("Control", "Contrôle"), "Consensus", t("Sites", "Sites"), t("SD-like", "Type SD"), body))


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    R = Results(os.path.abspath(sys.argv[1]))
    figdir = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else R.path("figures")
    outdir = os.path.abspath(sys.argv[3]) if len(sys.argv) > 3 else R.path("report")
    os.makedirs(outdir, exist_ok=True)
    M = metrics(R, figdir)
    info = run_info(R)
    run_date = (info.get("completed") or "")[:10] or date.today().isoformat()
    xlsx = os.path.join(outdir, "30s_footprint_supplementary.xlsx")
    sheets = build_workbook(R, figdir, xlsx, run_date)
    doc, _ = page(R, figdir, xlsx, sheets, M)
    out = os.path.join(outdir, "30s_footprint_report.html")
    with open(out, "w", encoding="utf-8") as f:
        f.write(doc)
    print("written: %s (%.1f MB), %s (%d sheets)" % (out, os.path.getsize(out) / 1e6, xlsx, len(sheets) + 1))


if __name__ == "__main__":
    main()
