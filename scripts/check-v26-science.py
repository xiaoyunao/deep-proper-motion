"""Cross-check public v2.6 population counts before using them in a report."""
from argparse import ArgumentParser
from collections import Counter
import json
from pathlib import Path


def verify(folder):
    def load(name):
        return json.loads((folder/f"v26_{name}_summary.json").read_text())

    def check(actual, expected, name):
        if actual!=expected:
            raise ValueError(f"{name}: found {actual}, expected {expected}")

    parts=[load(f"m0_increment_{i}_of_6") for i in range(6)]
    check([p["shard"] for p in parts],list(range(6)),"registered shards")
    check(len({p["registry"] for p in parts}),1,"footprint registry")
    origins=sum(p["origins"] for p in parts)
    owner=load("closed_all-owners")
    check(origins,18110,"input coverage")
    check(owner["origins"],origins,"owner coverage")
    inputs=Counter()
    for p in parts:
        inputs.update(p["states"])
    with_owner=sum(p["deferred_with_owner"] for p in parts)
    expected=inputs.copy()
    expected["finite_candidate"]+=with_owner
    expected["outside_registered_footprint"]+=inputs["cross_owner_deferred"]-with_owner
    check(Counter(owner["states"]),expected,"terminal origin rows")
    pilot=load("bounded_owner_parity")
    old_pilot=load("closed_ordinary-owners")
    check(pilot["original"],old_pilot["catalogue_sha256"],"ordinary parity baseline")
    check(pilot["origins"],old_pilot["origins"],"ordinary parity coverage")
    check(pilot["counts"]["new_states"],sum(r["candidates"] for r in old_pilot["modes"]),"ordinary candidate parity")
    check(pilot["counts"]["incremental_solutions"],sum(r["closed"] for r in old_pilot["modes"]),"ordinary unique parity")
    total_extra=sum(int(r["closed"]) for r in owner["modes"])
    added_long=sum(int(r["long_joint"]) for r in owner["modes"])
    density=load("physical_density")
    check(density["all_owned"][:2],[85860706,added_long],"original and added long-baseline states")
    check(sum(density["all_owned"]),85860706+total_extra,"unique ground states")
    check(density["within_mask"][0],85209477,"fixed-mask original ground states")
    inv=load("mother_audit_all_owners")
    check(sum(r["n"] for r in inv["ground"]),85860706+total_extra,"physical mother table")
    check(sum(r["long_joint"] for r in inv["ground"]),density["recommended_long_joint"]["all_owned"],
          "morphology-independent long-baseline selection")
    for key,row in inv["native"].items():
        check(sum(row["states"].values()),row["parent"],f"{key} native rows")
    aliases=load("alias_all_owners")
    check(aliases["ground"],owner["catalogue_sha256"],"native member links")
    roles=load("ground_calibration_roles")
    check(roles["ownership_sha256"],owner["catalogue_sha256"],"calibration role ownership")
    check(sum(roles["roles"].values()),85860706+total_extra,"calibration role denominator")
    mode=load("ground_mode_validation")
    check(mode["closure"],owner["catalogue_sha256"],"mode-specific validation")
    check(mode["m0_alone"],load("qso_update")["all_reliable"],"frozen spectroscopic control")
    q=mode["spectral_changes"]
    check(q["retained"]+q["lost"],mode["m0_alone"],"original QSO denominator")
    check(q["retained"]+q["previously_missing"],mode["combined_matches"],"competitive QSO matches")
    check(sum(mode["combined_counts"].values()),mode["combined_matches"],"QSO modes")
    independent=load("qso_reference_independence")
    check(independent["role_sha256"],roles["file_sha256"],"spectral reference roles")
    check(independent["spectral_sha256"],mode["private_qso_sha256"],"spectroscopic identities")
    for label,n in (("frozen",mode["m0_alone"]),("expanded",mode["combined_matches"])):
        sample=independent[label]
        check(sample["n"],n,label+" spectral denominator")
        check(sum(sample["roles"].values()),n,label+" spectral role accounting")
        check(sample["withheld"]+sample["independent"],n,label+" spectral independence")
    for label in ("frozen","new_matterhorn","expanded"):
        for row in independent[label]["metrics"]:
            check(row["ground"]["n"]+row["withheld"],row["all_matches"],label+" spectral magnitude/mode")
            check(len({r["n"] for r in row["strict_three"].values()}),1,label+" strict same-source comparison")
    joint=load("long_joint_qso")
    check(joint["source"],independent["spectral_sha256"],"final map spectral pairing")
    check(joint["roles"],independent["role_sha256"],"final map reference exclusion")
    for name,g in joint["statistics"].items():
        rows=[r for r in independent["expanded"]["metrics"] if r["magnitude"]==name.replace("_","-")
              and r["mode"] in ("frozen_M0","added_long_joint")]
        check(g["n"],sum(r["ground"]["n"] for r in rows),"long joint map parent")
        for key,v in joint["strict_three"][name].items():
            check(v["n"],sum(r["strict_three"][key]["n"] for r in rows),"pooled strict QSO")
        cells=joint["spatial"][name]
        if len({c["pixel"] for c in cells})!=len(cells) or any(c["n"]<30 for c in cells) or sum(c["n"] for c in cells)>g["n"]:
            raise ValueError("Inconsistent final QSO map support")
    hlc=load("stripe82_all_owners")
    for t in mode["hlc_transitions"]:
        b=hlc["bins"][t["magnitude"].split("-")[0]]
        check([t["opportunity"],t["before"],t["expanded"]],
              [b["parent"],b["before"]["k"],b["expanded_long"]["k"]],"fixed HLC bin")
    budget=load("resource_accounting")
    check(budget["within_budget"],True,"newly billed resource limit")
    return dict(origins=origins,finite_ground_states=85860706+total_extra,added_long_joint=added_long,
                all_long_joint=density["recommended_long_joint"]["all_owned"],
                supported_grid_area_deg2=sum(row["supported_deg2"] for row in density["rows"]),
                finite_within_mask=sum(density["within_mask"]),unique_spectral_matches=mode["combined_matches"],
                node_hours=budget["cpu_node_hours"],owner_sha256=owner["catalogue_sha256"])


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("summaries",type=Path)
    print(json.dumps(verify(p.parse_args().summaries),indent=2))
