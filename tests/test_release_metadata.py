"""Public release metadata smoke test; requires no private data."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

def test_release_metadata_v020():
    cff = (ROOT / 'CITATION.cff').read_text(encoding='utf8')
    readme = (ROOT / 'README.md').read_text(encoding='utf8')
    assert 'version: 0.2.0' in cff
    assert 'biosensor-python-pipeline' in cff
    assert all(family in cff for family in ('Arboleda-García','Boada','Picó','Vignoni'))
    assert '10.5281/zenodo.24942535' in readme
    assert '10.5281/zenodo.24950282' in readme
    assert '10.5281/zenodo.23461067' in readme
    assert 'MEFL/Part' in readme
    assert (ROOT/'docs/RELEASE_v0.2.0.md').is_file()
