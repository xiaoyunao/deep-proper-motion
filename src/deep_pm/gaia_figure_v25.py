"""Plot observed Gaia DR4 support for frozen ground motions in audited cones."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from .io import digest, save_json
from .paper_figures_v25 import STYLE, read, save
from .stripe82_comparison_v24 import binomial


def draw(source, output):
    result=read(source)
    ranges=["20-21","21-22","22-23"]
    centers=np.array([20.5,21.5,22.5])
    values=np.array([
        [sum(p["matched_radii_arcsec"]["0.7"][r][i] for p in result["cells"]) for i in range(4)]
        for r in ranges
    ])
    if np.any(np.diff(values,axis=1)>0) or np.any(values[:,0]<20):
        raise ValueError("Malformed or unsupported Gaia match population")
    output.mkdir(parents=True,exist_ok=True)
    with plt.rc_context(STYLE):
        fig, ax=plt.subplots(figsize=(5.2,3.5),layout="constrained")
        for i,(label,color) in enumerate((("DR4 main-table counterpart","#7d5c93"),
                                         ("Finite DR4 proper motion","#be633d"),
                                         ("Reliable DR4 proper motion","#276888")),1):
            marker=[]
            for src in values:marker.append(binomial(int(src[i]),int(src[0])))
            y=np.array([r["rate"] for r in marker])
            lo,hi=np.array([r["wilson95"] for r in marker]).T
            err=np.maximum(0,np.array([y-lo,hi-y])*100)
            ax.errorbar(centers+(i-2)*.04,y*100,yerr=err,fmt="o-",ms=4,
                        lw=1.,capsize=2,color=color,label=label)
        ax.set(xlabel="Observed ground r (mag)",ylabel="Fraction of recommended sources (%)",
               xticks=[20,21,22,23],xlim=(20.,23.),ylim=(-3,103))
        ax.legend(loc="upper right",frameon=False)
        save(fig,output,"P5_gaia_dr4_complement")
    save_json(output/"v25_gaia_figure_manifest.json",dict(baseline=result["baseline"],
        source_sha256=digest(source),implementation_sha256=digest(Path(__file__)), cones=len(result["cells"]),
        ground_magnitude_bins=ranges, series=result["columns"], counts=values.tolist(),
        output_sha256={suffix:digest(output/f"P5_gaia_dr4_complement.{suffix}") for suffix in ("pdf","png")},dpi=300))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("summary",type=Path);p.add_argument("output",type=Path)
    a=p.parse_args();draw(a.summary,a.output)
