from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/"data"/"demo"
RESULTS=ROOT/"results"
RESULTS.mkdir(parents=True, exist_ok=True)
MARKERS=["marker_WOX","marker_PLT","marker_NAC","marker_SWEET","marker_LEA"]
MULTI=["transcript_module_score","protein_module_score","metabolite_module_score"]

def plot_umap(df,species,out):
    sub=df[df["species"]==species]
    fig,ax=plt.subplots(figsize=(6,5))
    for ct,part in sub.groupby("cell_type"):
        ax.scatter(part["umap_1"], part["umap_2"], s=18, alpha=.75, label=ct)
    ax.set_xlabel("UMAP-style coordinate 1"); ax.set_ylabel("UMAP-style coordinate 2"); ax.set_title(f"{species.replace('_',' ').title()} cell overview")
    ax.legend(frameon=False,fontsize=8); fig.tight_layout(); fig.savefig(RESULTS/out,dpi=180); plt.close(fig)

def main():
    tables=[pd.read_csv(DATA/f) for f in ["rice_cell_atlas_demo.csv","soybean_cell_atlas_demo.csv","faba_cell_multiomics_demo.csv"]]
    df=pd.concat(tables, ignore_index=True)
    plot_umap(df,"rice","rice_umap_overview.png"); plot_umap(df,"soybean","soybean_umap_overview.png"); plot_umap(df,"faba_bean","faba_cell_overview.png")
    marker=df.groupby(["species","cell_type"])[MARKERS].mean().reset_index(); marker.to_csv(RESULTS/"marker_expression_by_cell_type.csv", index=False)
    heat=marker.groupby("cell_type")[MARKERS].mean()
    fig,ax=plt.subplots(figsize=(7,4)); im=ax.imshow(heat.values,aspect="auto"); ax.set_xticks(range(len(MARKERS))); ax.set_xticklabels(MARKERS,rotation=45,ha="right"); ax.set_yticks(range(len(heat.index))); ax.set_yticklabels(heat.index); ax.set_title("Marker-like values by cell type"); fig.colorbar(im,ax=ax); fig.tight_layout(); fig.savefig(RESULTS/"marker_heatmap.png",dpi=180); plt.close(fig)
    trait=df.groupby(["species","cell_type"])["trait_bridge_score"].agg(["mean","std","count"]).reset_index(); trait.to_csv(RESULTS/"trait_bridge_summary.csv", index=False)
    rows=[]
    for (sp,ct),part in df.groupby(["species","cell_type"]):
        rows.append({"species":sp,"cell_type":ct,"top_marker":part[MARKERS].mean().idxmax(),"mean_trait_bridge_score":part["trait_bridge_score"].mean(),"note":"synthetic summary"})
    pd.DataFrame(rows).sort_values("mean_trait_bridge_score",ascending=False).to_csv(RESULTS/"regulator_pairing_summary.csv", index=False)
    faba=df[df["species"]=="faba_bean"]
    hyp=faba.groupby("cell_type")[MULTI+["trait_bridge_score"]].mean().reset_index()
    hyp["dominant_layer"]=hyp[MULTI].idxmax(axis=1)
    hyp["trait_hypothesis"]=hyp.apply(lambda r: f"{r['cell_type']} cells show a higher {r['dominant_layer']} value in this synthetic table",axis=1)
    hyp.to_csv(RESULTS/"cell_type_trait_hypotheses.csv", index=False)
    mat=hyp.set_index("cell_type")[MULTI]
    fig,ax=plt.subplots(figsize=(6.5,4)); im=ax.imshow(mat.values,aspect="auto"); ax.set_xticks(range(len(MULTI))); ax.set_xticklabels(MULTI,rotation=35,ha="right"); ax.set_yticks(range(len(mat.index))); ax.set_yticklabels(mat.index); ax.set_title("Faba bean module-score heatmap"); fig.colorbar(im,ax=ax); fig.tight_layout(); fig.savefig(RESULTS/"multiomic_module_heatmap.png",dpi=180); plt.close(fig)
    fig,ax=plt.subplots(figsize=(9,2.2)); ax.axis("off"); steps=["Cell identity","Marker values","Module scores","Trait hypothesis","Validation need"]; xs=np.linspace(.08,.92,len(steps))
    for i,(x,label) in enumerate(zip(xs,steps)):
        ax.text(x,.55,label,ha="center",va="center",bbox=dict(boxstyle="round,pad=.35",facecolor="white",edgecolor="black"))
        if i<len(steps)-1: ax.annotate("",xy=(xs[i+1]-.07,.55),xytext=(x+.07,.55),arrowprops=dict(arrowstyle="->",lw=1.5))
    ax.set_title("From cell table to cautious trait hypothesis"); fig.tight_layout(); fig.savefig(RESULTS/"cell_type_to_trait_flowchart.png",dpi=180); plt.close(fig)
    print(f"Wrote cell analysis outputs to {RESULTS}")
if __name__=="__main__": main()
