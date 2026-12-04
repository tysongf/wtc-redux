"""Part A driver: compute Low / Baseline / High first-principles impact maps for WTC 1 & WTC 2.

Writes `docs/impact_init_assumptions.md`, `results/impact_init/impact_maps.json`,
and `results/impact_init/impact_report.md` comparing blind entry holes, far-wall exits,
core damage counts, and SFRM stripping against physical observables & NIST Case A/B/C/D.
"""
from __future__ import annotations

import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from wtc12.data import IMPACT_DAMAGE_CASES
from wtc_impact.aircraft_data import write_assumptions_doc
from wtc_impact.penetration_physics import simulate_tower_impact


def _col_span_summary(perim_dmg: dict[str, dict[str, str]]) -> str:
    if not perim_dmg:
        return "none"
    fls_all = sorted({int(fl) for fls in perim_dmg.values() for fl, lvl in fls.items() if lvl in ("Severed", "Heavy")})
    if not fls_all:
        return "none"
    parts = []
    for fl in fls_all:
        cids = sorted(cid for cid, fls in perim_dmg.items() if fls.get(str(fl)) in ("Severed", "Heavy"))
        if cids:
            parts.append(f"Fl{fl}:{cids[0]}..{cids[-1]}({len(cids)})")
    return ", ".join(parts)


def main() -> None:
    write_assumptions_doc()
    out_dir = ROOT / "results" / "impact_init"
    out_dir.mkdir(parents=True, exist_ok=True)

    maps: dict[str, dict] = {}
    for tw in (1, 2):
        for lvl in ("Low", "Baseline", "High"):
            key = f"WTC{tw}_{lvl}"
            res = simulate_tower_impact(tw, lvl)
            maps[key] = res
            ps, cs = res["perim_summary"], res["core_summary"]
            print(
                f"{key:14s}: entry_perim(sev={len(ps['severed'])}, hvy={len(ps['heavy'])}, mod={len(ps['moderate'])}) "
                f"core(sev={len(cs['severed'])}, hvy={len(cs['heavy'])}, mod={len(cs['moderate'])}) "
                f"sfrm_core={len(res['sfrm_stripped_core_cols'])} exits={len(res['far_wall_exits'])}"
            )

    (out_dir / "impact_maps.json").write_text(json.dumps(maps, indent=2) + "\n")

    md = [
        "# Part A: First-Principles Boeing 767-200ER Impact Damage Report (`WTC 1` & `WTC 2`)",
        "",
        "Derived strictly from `767-200ER` mass, integral wing fuel distribution, trajectory brackets (`NCSTAR 1-2B` Tables 4-4, 7-4, 7-5, 9-2, 9-7, 9-10), and 283-column tower steel schedules without consulting NIST Case A/B/C/D.",
        "",
        "## 1. Summary Table vs. Photographic Entry Observables & NIST Case B/D",
        "",
        "| Case | Entry+Exit Perim Sev / Hvy (Total S+H) | Obs. Photo Entry Cut | Core Sev / Hvy / Mod (Total S+H) | NIST Final S+H (Case B/D) | Destroyed Floors | SFRM Core Stripped | Far-Wall Exits |",
        "|---|---|---|---|---|---|---|---|",
    ]
    obs_perim = {1: "35-37 (`NCSTAR 1`) / 40+3 (`1-6v2`)", 2: "33-34 (`NCSTAR 1`) / 34+4 (`1-6v2`)"}
    nist_core = {1: "6 + 3 = 9 (`Case B`)", 2: "10 + 1 = 11 (`Case D`)"}
    for tw in (1, 2):
        for lvl in ("Low", "Baseline", "High"):
            r = maps[f"WTC{tw}_{lvl}"]
            ps, cs = r["perim_summary"], r["core_summary"]
            p_tot = len(ps["severed"]) + len(ps["heavy"])
            c_tot = len(cs["severed"]) + len(cs["heavy"])
            ex_str = "; ".join(f"{e['packet']}@Fl{e['floor']}" for e in r["far_wall_exits"]) or "none"
            fls_d = sorted(int(k) for k in r["destroyed_floors"])
            fl_str = f"Fl {fls_d[0]}–{fls_d[-1]} ({len(fls_d)})" if fls_d else "none"
            md.append(
                f"| `WTC{tw}_{lvl}` | `{len(ps['severed'])}` / `{len(ps['heavy'])}` (**`{p_tot}`**) | "
                f"{obs_perim[tw]} | `{len(cs['severed'])}` / `{len(cs['heavy'])}` / `{len(cs['moderate'])}` (**`{c_tot}`**) | "
                f"{nist_core[tw]} | {fl_str} | `{len(r['sfrm_stripped_core_cols'])}/47` | {ex_str} |"
            )

    md.extend(["", "## 2. Floor-by-Floor Diagonal Perimeter Slit & Severed/Heavy Core Columns (Baseline)", ""])
    for tw in (1, 2):
        r = maps[f"WTC{tw}_Baseline"]
        md.append(f"### WTC {tw} (`Baseline`)")
        md.append(f"- **Floor-by-floor exterior cut:** {_col_span_summary(r['perim_damage'])}")
        core_sev = sorted(cid for cid, fls in r["core_damage"].items() if "Severed" in fls.values())
        core_hvy = sorted(cid for cid, fls in r["core_damage"].items() if "Severed" not in fls.values() and "Heavy" in fls.values())
        md.append(f"- **Core Severed (`{len(core_sev)}`):** `{', '.join(core_sev) or 'none'}`")
        md.append(f"- **Core Heavy (`{len(core_hvy)}`):** `{', '.join(core_hvy) or 'none'}`")
        md.append(f"- **SFRM-stripped core cols (`{len(r['sfrm_stripped_core_cols'])}/47`):** `{', '.join(r['sfrm_stripped_core_cols'])}`")
        if r["far_wall_exits"]:
            md.append(f"- **Far-wall exits:** `{r['far_wall_exits']}`")
        md.append("")

    # Compare Baseline core cols directly with NIST Case B/D overlap metric:
    for tw, nist_key in ((1, "W1_nist"), (2, "W2_nist")):
        r = maps[f"WTC{tw}_Baseline"]
        ours = {cid for cid, fls in r["core_damage"].items() if "Severed" in fls.values() or "Heavy" in fls.values()}
        nist_set = set(IMPACT_DAMAGE_CASES[nist_key]["severed_core"].keys())
        inter = sorted(ours & nist_set)
        md.append(f"- **WTC {tw} Blind Overlap vs. NIST `{nist_key}` core columns:** `{len(inter)}/{len(nist_set)}` overlapping IDs (`{', '.join(inter)}`), our total=`{len(ours)}` vs NIST=`{len(nist_set)}`.")

    (out_dir / "impact_report.md").write_text("\n".join(md) + "\n")


if __name__ == "__main__":
    main()

