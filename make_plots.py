"""Regenerate every data plot of the paper from source_data/SourceData.xlsx into output/."""
import sys; from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent / 'plots'))
import fig1, fig2, fig3, fig4, fig5, fig6, supp
for m in (fig1, fig2, fig3, fig4, fig5, fig6, supp):
    m.main(); print('done', m.__name__)
