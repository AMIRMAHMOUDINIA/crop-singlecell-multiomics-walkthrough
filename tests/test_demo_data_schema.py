from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[1]
def test_schema():
    df = pd.read_csv(ROOT / "data/demo/faba_cell_multiomics_demo.csv")
    required = {"cell_id", "cell_type", "umap_1", "umap_2", "transcript_module_score", "protein_module_score", "metabolite_module_score", "trait_bridge_score"}
    assert required.issubset(df.columns)
