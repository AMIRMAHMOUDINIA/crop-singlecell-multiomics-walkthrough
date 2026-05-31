from pathlib import Path
import numpy as np
import pandas as pd
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "demo"
DATA.mkdir(parents=True, exist_ok=True)
rng=np.random.default_rng(24)
cell_types=["meristem","epidermis","vascular","cortex","storage_parenchyma"]
centers={"meristem":(-2,1.2),"epidermis":(1.8,1),"vascular":(-.8,-1.8),"cortex":(1.5,-1.2),"storage_parenchyma":(0,.2)}
markers=["marker_WOX","marker_PLT","marker_NAC","marker_SWEET","marker_LEA"]
access=["accessibility_growth_program","accessibility_transport_program","accessibility_storage_program"]

def build(species,n=280,multi=False):
    rows=[]
    for i in range(n):
        ct=rng.choice(cell_types)
        cx,cy=centers[ct]
        vals={m:max(0,rng.gamma(1.2,.7)) for m in markers}
        if ct=="meristem": vals["marker_WOX"]+=3; vals["marker_PLT"]+=2
        if ct=="vascular": vals["marker_SWEET"]+=2.5; vals["marker_NAC"]+=1
        if ct=="storage_parenchyma": vals["marker_LEA"]+=2.5; vals["marker_SWEET"]+=1.5
        acc={"accessibility_growth_program":max(0,rng.normal(.7+(ct=="meristem")*1.3,.25)),"accessibility_transport_program":max(0,rng.normal(.7+(ct=="vascular")*1.4,.25)),"accessibility_storage_program":max(0,rng.normal(.7+(ct=="storage_parenchyma")*1.7,.25))}
        transcript=.55*vals["marker_SWEET"]+.35*vals["marker_LEA"]+rng.normal(0,.2)
        protein=.55*vals["marker_LEA"]+.25*vals["marker_NAC"]+rng.normal(0,.2)
        metabolite=.65*acc["accessibility_storage_program"]+.25*vals["marker_SWEET"]+rng.normal(0,.2)
        bridge=.35*transcript+.25*protein+.30*metabolite+.15*acc["accessibility_transport_program"]+rng.normal(0,.2)
        row={"cell_id":f"{species}_cell_{i:04d}","species":species,"cell_type":ct,"umap_1":round(rng.normal(cx,.42),4),"umap_2":round(rng.normal(cy,.42),4),"trait_bridge_score":round(bridge,4),"data_status":"synthetic_demo"}
        row.update({k:round(v,4) for k,v in vals.items()}); row.update({k:round(v,4) for k,v in acc.items()})
        if multi:
            row.update({"transcript_module_score":round(transcript,4),"protein_module_score":round(protein,4),"metabolite_module_score":round(metabolite,4)})
        rows.append(row)
    return pd.DataFrame(rows)

build("rice").to_csv(DATA/"rice_cell_atlas_demo.csv",index=False)
build("soybean").to_csv(DATA/"soybean_cell_atlas_demo.csv",index=False)
build("faba_bean", multi=True).to_csv(DATA/"faba_cell_multiomics_demo.csv",index=False)
print(f"Wrote cell demo data to {DATA}")
