from pathlib import Path

import openmm.app as app
import pytest

import pdbfixer


@pytest.mark.parametrize("extension", ["pdb", "cif"])
def test_load_from_url(tmp_path, extension):
    """Test that a file loaded from a URL matches the same file loaded by name."""
    pdb = app.PDBFile((Path(__file__).parent / "data" / "test.pdb").as_posix())
    path = tmp_path / f"test.{extension}"
    writer = app.PDBFile if extension == "pdb" else app.PDBxFile
    with open(path, "w") as file:
        writer.writeFile(pdb.topology, pdb.positions, file)

    fromFile = pdbfixer.PDBFixer(filename=path.as_posix())
    fromUrl = pdbfixer.PDBFixer(url=path.as_uri())

    assert fromUrl.source == path.as_uri()
    assert fromUrl.topology.getNumAtoms() == pdb.topology.getNumAtoms()
    atoms = [(a.name, a.residue.name, a.residue.id, a.residue.chain.id) for a in fromUrl.topology.atoms()]
    assert atoms == [(a.name, a.residue.name, a.residue.id, a.residue.chain.id) for a in fromFile.topology.atoms()]
    assert fromUrl.positions == fromFile.positions
