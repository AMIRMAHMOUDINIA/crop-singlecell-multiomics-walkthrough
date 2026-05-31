from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
def test_outputs_exist():
    for rel in ["results/faba_cell_overview.png", "results/multiomic_module_heatmap.png", "results/cell_type_to_trait_flowchart.png", "results/cell_type_trait_hypotheses.csv"]:
        path = ROOT / rel
        assert path.exists()
        assert path.stat().st_size > 0
