import random
import tracemalloc

import numpy as np
import pytest

pytest.importorskip("atomium")
import atomium  # noqa: E402
from atomium import structures as st  # noqa: E402
from scipy.spatial.distance import cdist  # noqa: E402

from bio_rs import atomium as ba  # noqa: E402


@pytest.fixture(autouse=True)
def _restore():
    yield
    ba.uninstall()


def atom_line(record, serial, name, resname, chain, resnum, x, y, z, element):
    return "%-6s%5d %-4s %3s %s%4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s" % (
        record, serial, name, resname, chain, resnum, x, y, z, element)


def make_model(seed, residues=(14, 9), box=30.0, ligands=2, waters=5, grid=False):
    """A synthetic model: polymer chains, a few ligand atoms and waters, parsed by atomium."""
    rng = random.Random(seed)
    lines, serial = [], 0
    for index, count in enumerate(residues):
        chain = "ABCDEFGH"[index]
        for res in range(1, count + 1):
            for name, element in (("N", "N"), ("CA", "C"), ("C", "C"), ("O", "O")):
                serial += 1
                lines.append(atom_line("ATOM", serial, name, "ALA", chain, res, rng.uniform(0, box),
                                       rng.uniform(0, box), rng.uniform(0, box), element))
        lines.append("TER")
    for k in range(ligands):
        for name, element in (("C1", "C"), ("O1", "O"), ("N1", "N")):
            serial += 1
            lines.append(atom_line("HETATM", serial, name, "GOL", "A", 100 + k, rng.uniform(0, box),
                                   rng.uniform(0, box), rng.uniform(0, box), element))
    for k in range(waters):
        serial += 1
        lines.append(atom_line("HETATM", serial, "O", "HOH", "A", 200 + k, rng.uniform(0, box),
                               rng.uniform(0, box), rng.uniform(0, box), "O"))
    model = atomium.utilities.parse_string("\n".join(lines) + "\nEND\n", "synthetic.pdb").model
    if grid:
        model.optimise_distances()
    return model


def ids(atoms):
    return sorted(a.id for a in atoms)


def raises_like(fn_a, fn_b):
    """Both calls fail with the same exception type and message, or return equal id lists."""
    try:
        a = ids(fn_a())
    except Exception as e:  # noqa: BLE001
        with pytest.raises(type(e)) as info:
            fn_b()
        assert str(info.value) == str(e)
        return None
    return a, ids(fn_b())


def test_enabled():
    assert ba.enabled()
    assert ba._source_ok()


@pytest.mark.parametrize("grid", [False, True])
@pytest.mark.parametrize("seed", range(4))
def test_same_atoms_as_upstream(seed, grid):
    model = make_model(seed, grid=grid)
    rng = random.Random(100 + seed)
    atoms = sorted(model.atoms(), key=lambda a: a.id)
    centres = [a.location for a in rng.sample(atoms, 6)] + [(rng.uniform(-5, 35), rng.uniform(-5, 35), rng.uniform(-5, 35)) for _ in range(6)]
    compared = failed_alike = 0
    for centre in centres:
        for radius in (0, 1, 3.5, 7.25, 12, 40):
            for kwargs in ({}, {"element": "C"}, {"name": "CA"}, {"element__regex": "[NO]"}):
                got = raises_like(lambda: ba._UP(model, centre, radius, **kwargs),
                                  lambda: ba._fast(model, centre, radius, **kwargs))
                if got is None:  # upstream raised (a point outside the distance grid): so did we, with the same message
                    failed_alike += 1
                else:
                    assert got[0] == got[1]
                    compared += 1
    assert compared >= 120 and (grid or failed_alike == 0)


@pytest.mark.parametrize("grid", [False, True])
def test_public_api_after_install(grid):
    model = make_model(11, residues=(20, 12, 8), grid=grid)
    atoms = sorted(model.atoms(), key=lambda a: a.id)
    residues = list(model.residues())[:6]
    chains = sorted(model.chains(), key=lambda c: c.id)
    ligands = list(model.ligands())

    def collect():
        out = []
        for atom in atoms[::7]:
            out.append(ids(atom.nearby_atoms(6)))
            out.append(sorted(str(h) for h in atom.nearby_hets(5)))
            out.append(sorted(c.id for c in atom.nearby_chains(5)))
        for res in residues:
            out.append(ids(res.nearby_atoms(5)))
        for chain in chains:
            out.append(ids(chain.nearby_atoms(4)))
        for lig in ligands:
            out.append(ids(lig.nearby_atoms(8)))
            out.append(ids(model.atoms_in_sphere(lig.atom().location, 9, element="C")))
        return out

    want = collect()
    ba.install()
    assert st.AtomStructure.atoms_in_sphere is ba.atoms_in_sphere
    assert collect() == want
    ba.uninstall()
    assert st.AtomStructure.atoms_in_sphere is ba._UP
    assert collect() == want


def test_distances_are_the_rows_upstream_takes():
    """Row 0 of the N x N matrix and the 1 x N matrix hold the same bits, for every size and scale."""
    rng = np.random.default_rng(7)
    for n in (1, 2, 3, 4, 5, 7, 8, 9, 15, 16, 17, 31, 33, 100, 257, 1000, 4099):
        for scale in (1e-6, 1.0, 37.5, 1e5, 1e150):
            Y = rng.normal(0, scale, (n, 3))
            loc = tuple(rng.normal(0, scale, 3))
            full = cdist(np.tile(loc, [n, 1]), Y)[0]
            one = cdist(ba._plain_point(loc), Y)[0]
            assert full.tobytes() == one.tobytes()
    special = np.array([[0.0, -0.0, 1.0], [np.inf, 1.0, 2.0], [np.nan, 0.0, 0.0], [1e308, 1e308, 1e308], [5e-324, 0, 0]])
    for loc in ((0.0, 0.0, 0.0), (np.nan, 1.0, 2.0), (np.inf, 0.0, 0.0), (1e308, -1e308, 0.0)):
        full = cdist(np.tile(loc, [len(special), 1]), special)[0]
        one = cdist(ba._plain_point(loc), special)[0]
        assert full.tobytes() == one.tobytes()
    ints = np.array([[3, 4, 0], [0, 0, 0], [5, 12, 0]])
    assert cdist(np.tile((0, 0, 0), [3, 1]), ints)[0].tobytes() == cdist(ba._plain_point((0, 0, 0)), ints)[0].tobytes()


def test_the_distance_step_gets_one_query_point(monkeypatch):
    model = make_model(3)
    shapes = []
    real = ba._cdist
    monkeypatch.setattr(ba, "_cdist", lambda a, b: (shapes.append((a.shape, b.shape)), real(a, b))[1])
    atom = next(iter(model.atoms()))
    ba.install()
    atom.nearby_atoms(6)
    assert shapes and all(a == (1, 3) for a, _ in shapes)
    assert shapes[0][1][1] == 3 and shapes[0][1][0] == len(list(model.atoms()))


def test_no_matrix_with_the_square_of_the_atom_count():
    model = make_model(5, residues=(1500,), ligands=0, waters=0, box=60.0)  # 6,000 atoms: upstream needs 288 MB
    atom = sorted(model.atoms(), key=lambda a: a.id)[3000]
    ba.install()
    tracemalloc.start()
    try:
        found = atom.nearby_atoms(6)
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    assert peak < 40e6
    ba.uninstall()
    assert ids(found) == ids(atom.nearby_atoms(6))


def test_boundary_atoms_are_kept_like_upstream():
    """Atoms at exactly the radius (3-4-5 triangles) and a hair beyond it."""
    lines = [atom_line("ATOM", 1, "CA", "ALA", "A", 1, 0.0, 0.0, 0.0, "C")]
    for k, (x, y, z) in enumerate([(3, 4, 0), (0, 5, 0), (5.001, 0, 0), (-3, -4, 0), (0, 0, 4.999), (6, 8, 0)], start=2):
        lines.append(atom_line("ATOM", k, "CA", "ALA", "A", k, x, y, z, "C"))
    lines.append("TER")
    model = atomium.utilities.parse_string("\n".join(lines) + "\nEND\n", "b.pdb").model
    for radius in (4.999, 5, 5.0, 5.001, 10, np.float32(5), np.float64(5), 10 - 1e-9):
        got = raises_like(lambda: ba._UP(model, (0, 0, 0), radius), lambda: ba._fast(model, (0, 0, 0), radius))
        assert got[0] == got[1]
    assert ids(ba._fast(model, (0.0, 0.0, 0.0), 5)) == [1, 2, 3, 5, 6]


@pytest.mark.parametrize("location", [(1, 2, 3), [1.5, 2.5, 3.5], np.array([1.0, 2.0, 3.0]), (np.float32(1), 2, 3.25),
                                      np.array([1, 2, 3]), (1, 2), (1, 2, 3, 4), "abc", None, 5, (1, 2, "x"), ((1, 2, 3),),
                                      np.array([[1.0, 2.0, 3.0]]), (float("nan"), 1.0, 1.0), (True, False, True)])
def test_odd_query_points_behave_like_upstream(location):
    model = make_model(8)
    for radius in (5, 12.5):
        res = raises_like(lambda: ba._UP(model, location, radius), lambda: ba._fast(model, location, radius))
        if res is not None:
            assert res[0] == res[1]


@pytest.mark.parametrize("radius", [0, -1, 2.5, np.float64(7.5), np.float32(7.5), 1e9, float("inf"), float("nan"), 3, True, np.int64(6)])
def test_odd_radii_behave_like_upstream(radius):
    model = make_model(9)
    for grid in (False, True):
        if grid:
            model.optimise_distances()
            if radius is not None and (isinstance(radius, float) and (radius != radius or radius == float("inf")) or radius == 1e9):
                continue  # the distance grid cannot take an infinite or enormous radius, upstream or not
        res = raises_like(lambda: ba._UP(model, (10.0, 10.0, 10.0), radius), lambda: ba._fast(model, (10.0, 10.0, 10.0), radius))
        if res is not None:
            assert res[0] == res[1]


def test_nothing_selected_fails_like_upstream():
    model = make_model(2)
    with pytest.raises(ValueError) as want:
        ba._UP(model, (1.0, 2.0, 3.0), 5, element="Xx")
    with pytest.raises(ValueError) as got:
        ba._fast(model, (1.0, 2.0, 3.0), 5, element="Xx")
    assert str(got.value) == str(want.value)
    ba.install()
    with pytest.raises(ValueError) as via_api:
        model.atoms_in_sphere((1.0, 2.0, 3.0), 5, element="Xx")
    assert str(via_api.value) == str(want.value)


def test_empty_candidate_selection_runs_once(monkeypatch):
    model = make_model(3)
    queries = []

    def atoms(*args, **kwargs):
        queries.append((args, kwargs))
        return set()

    monkeypatch.setattr(model, "atoms", atoms)
    with pytest.raises(ValueError):
        ba._fast(model, (1, 2, 3), 5, element="Xx")
    assert queries == [((), {"element": "Xx"})]


def test_unknown_upstream_version_uses_upstream(monkeypatch):
    monkeypatch.setattr(ba, "KNOWN_SOURCES", {"0" * 16})
    monkeypatch.setattr(ba, "_STATE", {})
    monkeypatch.setattr(ba, "_fast", lambda *a, **k: pytest.fail("the replacement must not run"))
    model = make_model(4)
    atom = next(iter(model.atoms()))
    ba.install()
    assert ids(atom.nearby_atoms(7)) == ids(ba._UP(model, atom.location, 7) - {atom})
    assert not ba.enabled()


def test_failing_selftest_uses_upstream(monkeypatch):
    monkeypatch.setattr(ba, "_STATE", {})
    monkeypatch.setattr(ba, "_selftest", lambda: False)
    monkeypatch.setattr(ba, "_fast", lambda *a, **k: pytest.fail("the replacement must not run"))
    model = make_model(4)
    ba.install()
    assert ids(model.atoms_in_sphere((5.0, 5.0, 5.0), 9)) == ids(ba._UP(model, (5.0, 5.0, 5.0), 9))
    assert not ba.enabled()


def test_the_selftest_catches_a_wrong_replacement(monkeypatch):
    real = ba._cdist
    monkeypatch.setattr(ba, "_cdist", lambda a, b: real(a, b) + 1.0)  # every distance one unit too long
    assert ba._selftest() is False


def test_a_changed_location_property_is_respected(monkeypatch):
    """If Atom.location is not upstream's, the numbers come from the property, as upstream's code reads them."""
    model = make_model(6)
    monkeypatch.setattr(st.Atom, "location", property(lambda self: tuple(self._location + 2.0)))
    for radius in (4, 9):
        want = ids(ba._UP(model, (9.0, 9.0, 9.0), radius))
        assert ids(ba._fast(model, (9.0, 9.0, 9.0), radius)) == want
    seen = []
    real = ba._cdist
    monkeypatch.setattr(ba, "_cdist", lambda a, b: (seen.append(b.copy()), real(a, b))[1])
    ba._fast(model, (9.0, 9.0, 9.0), 4)
    plain = np.array([a._location for a in model.atoms()])
    assert not np.array_equal(np.sort(seen[0], axis=0), np.sort(plain, axis=0))  # shifted by the property, not read raw


def test_install_uninstall_are_idempotent():
    before = st.AtomStructure.atoms_in_sphere
    assert before is ba._UP
    ba.install()
    ba.install()
    assert st.AtomStructure.atoms_in_sphere is ba.atoms_in_sphere
    assert ba.atoms_in_sphere.__doc__ == ba._UP.__doc__
    ba.uninstall()
    ba.uninstall()
    assert st.AtomStructure.atoms_in_sphere is before


def test_model_chain_and_residue_all_use_it():
    model = make_model(12)
    chain = sorted(model.chains(), key=lambda c: c.id)[0]
    residue = next(iter(chain.residues()))
    ba.install()
    for structure in (model, chain, residue):
        assert type(structure).atoms_in_sphere is ba.atoms_in_sphere
        assert ids(structure.atoms_in_sphere((10.0, 10.0, 10.0), 15)) == ids(ba._UP(structure, (10.0, 10.0, 10.0), 15))
