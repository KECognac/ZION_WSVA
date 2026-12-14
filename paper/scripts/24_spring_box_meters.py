"""Tidy the park's potable-water meter sheets (2015-2025) into one long CSV.

Input : data/park/ZION/meter_data/<year> Potable Water Meter Sheet.xlsx (one row per meter,
        a "<Mon> Read" and "<Mon> Used" column per month; readings in gallons).
Output: data/park/ZION/meter_data/meter_reads_2015_2025.csv, one row per meter and month.

The sheets' own "Used" columns are kept (vol_used_sheet) but are unreliable: a blank read makes
them negative or equal to the whole register. vol_used_gal is recomputed from consecutive
readings, spread evenly over the months since the last reading, and each row carries flags.
Readings are taken between the 1st and 10th of each month, so a row's volume covers roughly the
preceding month. Run: python paper/scripts/24_spring_box_meters.py
"""
from pathlib import Path
import re
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
D = ROOT / "data" / "park" / "ZION" / "meter_data"
OUT = D / "meter_reads_2015_2025.csv"
GAL_L = 3.785411784
MON = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
# spring-box (sandtrap) meters: meter number -> spring name and model spring id
SPRINGS = {2: ("Birch Spring", "ZION-2"), 3: ("Watercress Spring", "ZION-9"), 9: ("Wylie Springs", "ZION-7"),
           14: ("Upper Grotto", "ZION-4"), 15: ("Lower Grotto", "ZION-5"), 18: ("Temple of Sinawava Spring", "ZION-3")}


def sheet(year):
    f = D / f"{year} Potable Water Meter Sheet.xlsx"
    x = pd.read_excel(f, sheet_name=None, header=None)
    name = "Sheet1 (2)" if "Sheet1 (2)" in x else "Sheet1"  # 2024: 'Blank' is an empty template
    v = x[name]
    hdr = [str(h).strip() for h in v.iloc[0]]
    v = v.iloc[1:].copy()
    v.columns = hdr
    v = v[pd.to_numeric(v["No."], errors="coerce").between(1, 99)]
    loc = [h for h in hdr if h.startswith("Meter Location")][0]
    begin = [h for h in hdr if "Begin" in h][0]
    rows = []
    for _, r in v.iterrows():
        rows.append(dict(year=year, month=0, meter_no=int(r["No."]), location=str(r[loc]).strip(),
                         meter_read=pd.to_numeric(r[begin], errors="coerce"), vol_used_sheet=np.nan))
        for m, mon in enumerate(MON, 1):
            rc = [h for h in hdr if re.match(rf"{mon}\w* Read$", h)]
            uc = [h for h in hdr if re.match(rf"{mon}\w* Used$", h)]
            rows.append(dict(year=year, month=m, meter_no=int(r["No."]), location=str(r[loc]).strip(),
                             meter_read=pd.to_numeric(r[rc[0]], errors="coerce") if rc else np.nan,
                             vol_used_sheet=pd.to_numeric(r[uc[0]], errors="coerce") if uc else np.nan))
    return pd.DataFrame(rows)


def fy14():
    """Oct-Dec 2014 from the fiscal-year workbook, so January 2015 has its true previous reading."""
    f = D / "Meter Reads 2016-2018" / "FY16-FY18 Potable Water Meter Sheets.xlsx"
    rows = []
    for m, k in [(10, "OCT 14"), (11, "NOV 14"), (12, "DEC 14")]:
        v = pd.read_excel(f, sheet_name=k, header=None)
        v = v[pd.to_numeric(v[0], errors="coerce").between(1, 99)]
        for _, r in v.iterrows():
            rows.append(dict(year=2014, month=m, meter_no=int(r[0]), location=str(r[1]).strip(),
                             meter_read=pd.to_numeric(r[4], errors="coerce"), vol_used_sheet=r[5]))
    return pd.DataFrame(rows)


raw = pd.concat([fy14()] + [sheet(y) for y in range(2015, 2026)], ignore_index=True)
raw["location"] = raw.location.str.split().str.join(" ").groupby(raw.meter_no).transform("last")
raw.loc[raw.meter_read == 0, "meter_read"] = np.nan  # a zero register means "not read"
out = []
for no, g in raw.groupby("meter_no"):
    g = g.sort_values(["year", "month"]).copy()
    # "year begin" rows only seed the chain; drop them when they repeat the previous December read
    last, gap, prev_used = np.nan, 0, None
    recs = []
    for _, r in g.iterrows():
        if r.month == 0:
            if np.isnan(last) and not np.isnan(r.meter_read):
                last, gap = r.meter_read, 0
            elif not np.isnan(r.meter_read) and r.meter_read != last:
                last, gap = r.meter_read, 0  # new year began from a different register value
            continue
        gap += 1
        flags, vol = [], np.nan
        if no in SPRINGS and r.meter_read == last and no != 9:
            # spring boxes flow continuously: an unchanged register means the month was not read
            flags.append("read_repeated")
        elif np.isnan(r.meter_read):
            flags.append("missing_read")
        elif np.isnan(last):
            flags.append("no_previous_read")
            last, gap = r.meter_read, 0
        else:
            d = r.meter_read - last
            if d < 0:
                flags.append("register_decreased")  # meter replaced, reset or mistyped
            else:
                vol = d / gap
                if gap > 1:
                    flags.append(f"spread_over_{gap}_months")
            last, gap = r.meter_read, 0
        recs.append(dict(r, vol_used_gal=vol, flags=flags))
    out += recs
t = pd.DataFrame(out)
t["ym"] = t.year.astype(str) + "-" + t.month.astype(int).map("{:02d}".format)
days = 365.25 / 12  # readings fall between the 1st and 10th, so use the mean month
t["flow_gpm"] = t.vol_used_gal / (days * 1440)
t["flow_lps"] = t.vol_used_gal * GAL_L / (days * 86400)
t["spring"] = t.meter_no.map(lambda n: SPRINGS.get(n, ("", ""))[0])
t["model_id"] = t.meter_no.map(lambda n: SPRINGS.get(n, ("", ""))[1])

# repeated identical volumes (three or more months) are fill-ins, not readings
for no, g in t.groupby("meter_no"):
    v = g.vol_used_gal.where(g.vol_used_gal > 0)
    run = v.ne(v.shift()).cumsum()
    n = v.groupby(run).transform("size")
    for i in g.index[(n >= 3) & v.notna()]:
        t.at[i, "flags"] = t.at[i, "flags"] + ["repeated_value"]
# zero use, and volumes far from the meter's own median (factor of 3 either way)
for no, g in t.groupby("meter_no"):
    ok = g.vol_used_gal[(g.vol_used_gal > 0) & g["flags"].map(lambda f: not f)]
    med = ok.median()
    for i, v in g.vol_used_gal.items():
        if v == 0:
            t.at[i, "flags"] = t.at[i, "flags"] + ["zero"]
        elif v > 0 and med > 0 and abs(np.log(v / med)) > np.log(3):
            t.at[i, "flags"] = t.at[i, "flags"] + ["outlier_x3"]
t["usable"] = t["flags"].map(lambda f: all(x.startswith("spread_over") for x in f)) & (t.vol_used_gal > 0)
t = t[t.year >= 2015]
t["flags"] = t["flags"].map(";".join)
cols = ["location", "meter_no", "spring", "model_id", "year", "month", "ym", "meter_read", "vol_used_gal",
        "vol_used_sheet", "flow_gpm", "flow_lps", "usable", "flags"]
t = t[cols].sort_values(["meter_no", "ym"])
t = t.round({"vol_used_gal": 1, "flow_gpm": 3, "flow_lps": 4})
t.to_csv(OUT, index=False, float_format="%.12g")
s = t[t.spring != ""]
print(OUT, len(t), "rows;", t.meter_no.nunique(), "meters")
print(s.groupby("spring").agg(months=("ym", "size"), usable=("usable", "sum"),
                              med_lps=("flow_lps", lambda x: x[s.loc[x.index, "usable"]].median())).round(2))
