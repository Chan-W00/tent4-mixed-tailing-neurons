"""Rebuild the Figure 3 'previously reported' gene lists from the original supplementary tables with ONE rule set.

Rules (identical for every list):
  1. Selection = the criterion the compendium already used (reproduced from each source), so only the
     identifier handling changes: Hale S1 / S2 / S8 whole sheets; Hacisuleyman 2024 Rest PL-CLIP whole sheet;
     Stickels 2021 'Dendritically Enriched Genes'; Tushev 2018 Table S1 PASSData isoforms the authors classed
     celltype 'neuron-enriched' AND localisation 'neuropil' (their localisation analysis uses neuron-enriched
     genes only; tab 'Neuron_Neuropil_Long' = the long-3'UTR subset, kept as an alternative); Glock 2021
     Dataset S2 localization 'npl-translation-up' (807, Ribo-seq neuropil vs somata; the old Dataset S3 RNA
     log2FC > 1 & padj < 0.05 rule had no source in the paper and is kept only as an alternative);
     Shigeoka 2016 Table S1 adult-only translated (+ the alternatives: all adult-translated, author ratio
     axon/retina FPKM > 100 at adult).
  2. Identifiers -> the RNA-seq universe names (GRCm39 tables used in Figure 3):
     Ensembl gene ID when the source has one (Shigeoka); otherwise MGI (MRK_List1.rpt): the symbol is matched
     to an MGI gene by current symbol, withdrawn symbol or synonym, Excel-date corruptions (e.g. 2020-09-09)
     are turned back into Sept/Sep/Septin, March/Mar/Marchf, Dec candidates first; the gene is then written
     as whichever of its aliases is in the universe.  Rat lists (Tushev, Glock) go through MGI
     HOM_AllOrganism.rpt (rat symbol or synonym -> homology class -> mouse gene).  Ambiguous symbols
     (alias of > 1 gene, none of them a current symbol) are dropped and reported.
  3. Duplicates removed after mapping.
Outputs: lists_rebuilt.csv (long: list, source_symbol, mouse_name, status), list_summary.csv.
"""
import os
import re
import datetime as dt
import warnings
from collections import defaultdict

import pandas as pd

warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REF, OUT = os.path.join(HERE, 'ref'), HERE
SRC = r'DATA_ROOT/inputs/Desktop/Dendritic mRNA comparison'
GLOCK = r'DATA_ROOT/inputs/Documents/Backup files/Downloads/pnas.2113929118.sd03.xlsx'   # Dataset S3 (alternative only)
GLOCK_S2 = os.path.join(HERE, 'source_download_glock_S2', 'glock2021_datasetS2_npl_translation_up.txt')   # see its README
IN_RNA = r'DATA_ROOT/source/Figure 3/Brain tissue bulk RNA-seq'
GTF_NAMES = os.path.join(HERE, 'ref', 'vM35_gene_id_to_name.tsv')   # written by the server step, see README


# ---------------------------------------------------------------- universe (as previous_lists_dotplot_70x40mm.R)
def read_deseq(tissue):
    x = pd.read_csv(f'{IN_RNA}/TENT4_8-week_{tissue}_RNA-seq_GRCm39.csv')
    x.columns = [c.lower() for c in x.columns]
    x = x[x.gene.notna() & (x.gene != '')].assign(gene=lambda d: d.gene.str.strip())
    return x.sort_values('padj', na_position='last').drop_duplicates('gene')[['gene', 'basemean', 'log2foldchange', 'padj']]


m = read_deseq('Cortex').merge(read_deseq('Hippocampus'), on='gene', suffixes=('_ctx', '_hip'))
m = m[(m.basemean_ctx >= 10) & (m.basemean_hip >= 10)]
UNIVERSE = set(m.gene)

# ---------------------------------------------------------------- MGI aliases
mrk = pd.read_csv(os.path.join(REF, 'MRK_List1.rpt'), sep='\t', dtype=str).fillna('')
genes = mrk[mrk['Marker Type'] == 'Gene']
cur = genes[genes.Status == 'O']
alias_of = defaultdict(set)      # alias -> MGI IDs
aliases = defaultdict(set)       # MGI ID -> all names
current_symbol = {}
for _, r in cur.iterrows():
    mid = r['MGI Accession ID']
    current_symbol[mid] = r['Marker Symbol']
    names = {r['Marker Symbol']} | {s for s in r['Marker Synonyms (pipe-separated)'].split('|') if s}
    for n in names:
        alias_of[n].add(mid); aliases[mid].add(n)
for _, r in genes[genes.Status == 'W'].iterrows():
    for mid in [x.strip() for x in r['Current MGI Accession ID (if withdrawn)'].split(',') if x.strip()]:
        if mid in current_symbol:
            alias_of[r['Marker Symbol']].add(mid); aliases[mid].add(r['Marker Symbol'])
is_current = {s: mid for mid, s in current_symbol.items()}

# ---------------------------------------------------------------- rat -> mouse homology
hom = pd.read_csv(os.path.join(REF, 'HOM_AllOrganism.rpt'), sep='\t', dtype=str).fillna('')
mouse_by_class = hom[hom['Common Organism Name'] == 'mouse, laboratory'].groupby('DB Class Key')['Mouse MGI ID'].apply(set).to_dict()
rat = hom[hom['Common Organism Name'] == 'rat']
rat_current, rat_syn = defaultdict(set), defaultdict(set)
for _, r in rat.iterrows():
    rat_current[r.Symbol].add(r['DB Class Key'])
    for s in r.Synonyms.split('|'):
        if s:
            rat_syn[s].add(r['DB Class Key'])
# a current rat symbol wins over the same string used as another gene's synonym (rat Scd vs Scd2 alias 'Scd'),
# as on the mouse side (current symbol before alias)
rat_class = {n: rat_current.get(n) or rat_syn[n] for n in set(rat_current) | set(rat_syn)}

MONTH = {3: ['March', 'Mar', 'Marchf'], 9: ['Sept', 'Sep', 'Septin'], 12: ['Dec'], 2: ['Feb'], 10: ['Oct'], 11: ['Nov']}


def date_candidates(v):
    if isinstance(v, (dt.datetime, pd.Timestamp)):
        d = v
    elif re.fullmatch(r'\d{5}(\.0)?', str(v).strip()):
        # Excel date serial written out as a number (e.g. 37135); day 0 = 1899-12-30
        d = dt.datetime(1899, 12, 30) + dt.timedelta(days=int(float(v)))
    else:
        mt = re.match(r'^(\d{4})-(\d{2})-(\d{2})', str(v))
        if not mt:
            return []
        d = dt.datetime(int(mt.group(1)), int(mt.group(2)), int(mt.group(3)))
    # Excel turns "Sept9" into 2020-09-09 (day = gene number, current year), but "Sept5" can also become
    # 2005-09-01 (year = gene number, day defaulted to 1). Day 1 with a 2000-2030 year -> use the year.
    nums = [d.year % 100] if (d.day == 1 and 2000 <= d.year <= 2030) else [d.day]
    return [p + str(n) for p in MONTH.get(d.month, []) for n in nums]


def to_universe(mids):
    # an alias that is the current symbol of a DIFFERENT gene is never used (Ticrr's old name Lrrk1, Rhox8's
    # synonym Tox, Rpph1's synonym Parp2): in the universe that name is the other gene
    out = set()
    for mid in mids:
        hit = {a for a in aliases[mid] & UNIVERSE if is_current.get(a, mid) == mid}
        if hit:
            out.add(current_symbol[mid] if current_symbol[mid] in hit else sorted(hit)[0])
    return out


def resolve_mouse(sym):
    """-> (universe name or None, status)"""
    raw = sym
    cands = date_candidates(sym)
    if cands:
        for c in cands:
            if c in UNIVERSE:
                return c, 'excel-date restored'
            if c in alias_of:
                u = to_universe(alias_of[c])
                if len(u) == 1:
                    return u.pop(), 'excel-date restored'
        return None, 'excel-date unresolved'
    sym = str(sym).strip().strip("'").strip()
    if sym in UNIVERSE:
        return sym, 'as given'
    if sym in is_current:
        u = to_universe({is_current[sym]})
        return (u.pop(), 'renamed (MGI)') if u else (None, 'not in universe')
    if sym in alias_of:
        u = to_universe(alias_of[sym])
        if len(u) == 1:
            return u.pop(), 'renamed (MGI)'
        return (None, 'ambiguous alias') if u else (None, 'not in universe')
    return None, 'unknown symbol'


def resolve_rat(sym):
    """Homology class first. If the class has several mouse genes in the universe, the one with the rat
    symbol's own name is taken (Calm1/2/3-type families); with no homology entry, a mouse gene of the
    identical symbol is accepted and flagged."""
    sym = str(sym).strip()
    if date_candidates(sym):
        u, st = resolve_mouse(sym)
        return u, st
    classes = rat_class.get(sym, set())
    if not classes and sym != sym[:1].upper() + sym[1:].lower() and not sym.startswith(('LOC', 'RGD')):
        # letter-case typo in the source (rnf141, FAM120C): retry in rodent nomenclature case
        u, st = resolve_rat(sym[:1].upper() + sym[1:].lower())
        if u is not None:
            return u, st + ' (case corrected)'
    if not classes:
        if sym in UNIVERSE:
            return sym, 'same symbol (no homology entry)'
        # an outdated rat symbol that is also an (outdated) mouse symbol, e.g. Fam19a5 -> Tafa5
        u, st = resolve_mouse(sym)
        if u is not None:
            return u, 'rat symbol resolved via mouse nomenclature'
        if st == 'not in universe':
            return None, 'not in universe (via mouse nomenclature)'
        return None, 'no rat-mouse homology'
    mids = set().union(*[mouse_by_class.get(c, set()) for c in classes]) - {''}
    u = to_universe(mids)
    if len(u) == 1 and sym in UNIVERSE and sym not in u:
        # MGI class points to another gene although a mouse gene of the same name exists (rat Slc25a17 in the
        # St13 class, Pcdhgb8 in the Pcdhga7 class, C4a -> C4b): treated as ambiguous
        return None, 'ambiguous ortholog (homology class vs same-name mouse gene)'
    if len(u) == 1:
        return u.pop(), 'rat->mouse ortholog'
    if sym in u:
        return sym, 'rat->mouse ortholog (family, same symbol)'
    return (None, 'ambiguous ortholog') if u else (None, 'ortholog not in universe')


# ---------------------------------------------------------------- sources with their selection rule
def xl(path, sheet, **kw):
    return pd.read_excel(path, sheet_name=sheet, **kw)


hale = f'{SRC}/Dendritic, Hale, 2021.xlsx'
tushev = xl(f'{SRC}/Dendritic, Tushev, 2018.xls', None)
tushev_nn = tushev['PASSData'][(tushev['PASSData']['celltype.class'] == 'neuron-enriched')
                               & (tushev['PASSData']['localisation.class'] == 'neuropil')]
SOURCES = {
    'Hale 2021, Dendrite-present': ('mouse', xl(hale, 'Table S1 dendrite-present mRNAs').iloc[:, 0]),
    'Hale 2021, Dendrite-enriched': ('mouse', xl(hale, 'Table S2 dendrite-enriched').iloc[:, 0]),
    'Hale 2021, Dendritic FMRP target': ('mouse', xl(hale, 'Table S8 dendritic FMRP targets').iloc[:, 0]),
    'Hacisuleyman 2024, PSD95 proximity (PL-CLIP)': ('mouse', xl(f'{SRC}/Dendritic, Ezgi, 2024.xlsx', 'Suppl. Table 1_Rest PL-CLIP').GeneName),
    'Tushev 2018, Neuropil-enriched': ('rat', tushev_nn['gene.symbol']),
    'Tushev 2018, Neuropil-enriched long 3UTR (alternative)': ('rat', tushev['Neuron_Neuropil_Long']['gene.symbol']),
    'Stickels 2021, Dendrite-enriched': ('mouse', xl(f'{SRC}/Dendritic, Stickels, 2021.xlsx', 'Dendritically Enriched Genes').iloc[:, 0]),
    'Glock 2021, Neuropil-translated': ('rat', pd.Series(open(GLOCK_S2, encoding='utf-8').read().split())),
    'Glock 2021, Neuropil RNA log2FC>1 padj<0.05 (alternative, not from the paper)':
        ('rat', (lambda g: g.gene[(g.rna_log2FC > 1) & (g.rna_padj < 0.05)])(xl(GLOCK, 'Sheet1'))),
}

# Shigeoka 2016: Ensembl IDs
shg = pd.read_excel(f'{SRC}/Axonal, Toshiaki, 2016.xlsx')
shg.columns = list(shg.columns[:12]) + ['dE17', 'dP0', 'dP7', 'dAd']
gid2name = pd.read_csv(GTF_NAMES, sep='\t').set_index('gene_id').gene_name.to_dict() if os.path.exists(GTF_NAMES) else {}
adult = shg.dAd != '-'
earlier = (shg.dE17 != '-') | (shg.dP0 != '-') | (shg.dP7 != '-')
ratio = shg['Adult_axon_FPKM'] / shg['Adult_retina_FPKM'].where(shg['Adult_retina_FPKM'] > 0)
ratio = ratio.fillna(float('inf')).where(shg['Adult_axon_FPKM'] > 0, 0)
SHIGEOKA = {'Shigeoka 2016, Axon (adult-only translated)': shg[adult & ~earlier],
            'Shigeoka 2016, Axon (all adult-translated)': shg[adult],
            'Shigeoka 2016, Axon-enriched (adult axon/retina > 100)': shg[ratio > 100]}

rows = []
for name, (species, ser) in SOURCES.items():
    for v in ser.dropna():
        if isinstance(v, str) and not v.strip():
            continue
        u, st = (resolve_mouse if species == 'mouse' else resolve_rat)(v)
        rows.append(dict(list=name, species=species, source_symbol=str(v), mouse_name=u, status=st))
for name, df in SHIGEOKA.items():
    for sym, gid in zip(df.symbol, df.ID):
        n = gid2name.get(str(gid))
        if n and n in UNIVERSE:
            rows.append(dict(list=name, species='mouse', source_symbol=sym, mouse_name=n, status='Ensembl ID'))
        else:
            u, st = resolve_mouse(sym)
            rows.append(dict(list=name, species='mouse', source_symbol=sym, mouse_name=u, status=st if not n else 'Ensembl ID, ' + st))
R = pd.DataFrame(rows)
R.to_csv(os.path.join(OUT, 'lists_rebuilt.csv'), index=False)

summ = (R.assign(mapped=R.mouse_name.notna())
          .groupby('list')
          .agg(source_entries=('source_symbol', 'size'), source_unique=('source_symbol', 'nunique'),
               mapped_unique=('mouse_name', 'nunique'))
          .reset_index())
st = R.pivot_table(index='list', columns='status', values='source_symbol', aggfunc='count', fill_value=0).reset_index()
summ = summ.merge(st, on='list')
summ.to_csv(os.path.join(OUT, 'list_summary.csv'), index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
print(summ.to_string(index=False))
print('universe', len(UNIVERSE))
