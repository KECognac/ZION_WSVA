"""m04_table1_tracer_data.py -- Table 1 of the merged paper: tracer data for the seven sampled springs, from the
sample tables of this pipeline. Run from the repository root after 00-23:

    python paper/scripts/merged/m04_table1_tracer_data.py   ->  paper/outputs/tables/merged/table1_tracer_data.csv

Young-water fractions are left out on purpose (section 3.1). Wells are in ESM Table S1. The 1988-1989 tritium is
in TU (converted from pCi/L by make_sample_tables.R)."""
from pathlib import Path
import pandas as pd

R = Path(__file__).resolve().parents[3]
T = R / 'paper/outputs/tables'
OUT = T / 'merged'
OUT.mkdir(exist_ok=True)
tri = pd.read_csv(R / 'data/park/ZION/paper/data/derived/tritium_samples.csv')
iso = pd.read_csv(T / 'tableS2_isotopes.csv')
c14 = pd.read_csv(T / 'tableS3_c14_by_site.csv').set_index('Site')
path = pd.read_csv(T / 'table3_synthesis.csv').set_index('Location').path
# model groups: particle tracking, navajo_gw_model/scripts/paper_numbers.py (LOCAL, REGIONAL)
GROUP = {'Weeping Rock': 'Regional', "Larry's Grotto": 'Regional', 'The Grotto': 'Regional', 'Lower Grotto Sandtrap': 'Regional',
         'Refrigerator Spring': 'Local', 'Birch Spring': 'Local', 'Echo Canyon Spring': 'Not in model'}
# corrected ages that are not a NETPATH range (section 3.2)
NOTE = {'The Grotto': 'No plausible model', 'Refrigerator Spring': 'No plausible model', 'Lower Grotto Sandtrap': '70–4,400 (bounds)'}


def f(v, k):
    return f'{v:,.{k}f}'


def span(s, k):
    a, b = f(s.min(), k), f(s.max(), k)
    return a if a == b else f'{a}–{b}'


rows = []
for s in GROUP:
    g = tri[tri.Location == s]; h = g[g.Tritium.notna()]; c = g.Cond.dropna()
    i = iso[iso.label.str.startswith('Lower Grotto')] if s == 'Lower Grotto Sandtrap' else iso[iso.group == s]
    cls = h.cls.value_counts()
    k14 = 'Lower Grotto' if s == 'Lower Grotto Sandtrap' else s
    w = c14.loc[k14] if k14 in c14.index else None
    age = '–' if w is None else (f"{f(w['min'], 0)}–{f(w['max'], 0)}" if pd.notna(w['min']) else NOTE[s])
    # decimals as in the paper: three for 2025, none from 10 TU, two below 0.1 TU, otherwise one
    lo = h.Tritium.min()
    dec = 3 if h.date.str[:4].max() == '2025' else (0 if lo >= 10 else (2 if lo < 0.1 else 1))
    rows.append({'Spring': s, 'Path': path[s], 'Model group': GROUP[s], 'Sampled (3H)': '1988–1989' if h.date.str[:4].nunique() > 1 else h.date.str[:4].iloc[0],
                 '3H (TU)': span(h.Tritium, dec), 'n 3H': len(h),
                 'P/Mx/Mo': '/'.join(str(cls.get(k, 0)) for k in ('Premodern', 'Mixed', 'Modern')),
                 '14C (pmc)': '–' if w is None else f'{w.pmc:.1f}', 'Corrected 14C age (yr)': age,
                 'Cond mean': f(c.mean(), 0), 'Cond range': span(c, 0), 'n cond': len(c),
                 'f_snow': f(i.fsnow.mean(), 2), 'n isotopes': len(i)})
d = pd.DataFrame(rows).set_index('Spring')
# checks against the text (sections 3.1, 5.1)
assert d['n 3H'].sum() == 22
assert [sum(int(v.split('/')[j]) for v in d['P/Mx/Mo']) for j in range(3)] == [7, 12, 3]
for s, v in {'Weeping Rock': '2.0–2.9', 'The Grotto': '1.4–1.9', 'Refrigerator Spring': '0.5–1.6', "Larry's Grotto": '0.09–0.81',
             'Echo Canyon Spring': '10–14',
             'Lower Grotto Sandtrap': '0.131', 'Birch Spring': '0.013'}.items():
    assert d.loc[s, '3H (TU)'] == v, (s, d.loc[s, '3H (TU)'])
assert list(d.loc["Larry's Grotto", ['Cond mean', 'Cond range', 'n cond']]) == ['1,582', '1,508–1,671', 6]
assert list(d.loc['Weeping Rock', ['Cond mean', 'Cond range', 'n cond']]) == ['1,187', '1,079–1,250', 5]
assert list(d.loc['Echo Canyon Spring', ['f_snow', 'n isotopes']]) == ['0.58', 4]
# The Grotto of Kimball and Christensen (1996) is Upper Grotto in the paper (its name in the park today)
d = d.rename(index={'The Grotto': 'Upper Grotto'})
d.to_csv(OUT / 'table1_tracer_data.csv')
print(d.to_string())
