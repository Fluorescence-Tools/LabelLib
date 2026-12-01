"""sourceClearRadius: cells near the source are free for the linker, as Olga's
ignoreSphere (fretAV.cpp) and IMP.bff's allowed sphere do. 0 (the default)
leaves every result as before."""
import numpy as np
import LabelLib as ll

# an attachment point buried between four atoms 1.6 A away (a CB between its
# neighbours), with open space beyond
SOURCE = np.array([0.0, 0.0, 0.0])
CAGE = np.array([[1.6, 0, 0, 1.7], [-1.6, 0, 0, 1.7], [0, 1.6, 0, 1.7], [0, -1.6, 0, 1.7],
                 [0, 0, -1.6, 1.7], [12.0, 0, 0, 3.0]]).T


def n_points(grid):
    return int(np.count_nonzero(np.asarray(grid.grid) > 0))


def test_default_is_unchanged():
    a = ll.dyeDensityAV1(CAGE, SOURCE, 20.0, 4.5, 3.5, 0.9)
    b = ll.dyeDensityAV1(CAGE, SOURCE, 20.0, 4.5, 3.5, 0.9, sourceClearRadius=0.0)
    assert list(a.grid) == list(b.grid)
    a3 = ll.dyeDensityAV3(CAGE, SOURCE, 20.0, 4.5, [5.0, 4.5, 1.5], 0.9)
    b3 = ll.dyeDensityAV3(CAGE, SOURCE, 20.0, 4.5, [5.0, 4.5, 1.5], 0.9, sourceClearRadius=0.0)
    assert list(a3.grid) == list(b3.grid)


def test_buried_source_is_walled_in_without_it():
    assert n_points(ll.dyeDensityAV1(CAGE, SOURCE, 20.0, 4.5, 3.5, 0.9)) == 0


def test_clearing_lets_the_linker_leave():
    for av in (ll.dyeDensityAV1(CAGE, SOURCE, 20.0, 4.5, 3.5, 0.9, sourceClearRadius=4.95),
               ll.dyeDensityAV3(CAGE, SOURCE, 20.0, 4.5, [5.0, 4.5, 1.5], 0.9, sourceClearRadius=4.95),
               ll.dyeDensityAV1_arr(CAGE.T, SOURCE, 20.0, 4.5, 3.5, 0.9, sourceClearRadius=4.95)):
        assert n_points(av) > 1000
    # the dye itself still does not overlap the atoms: clearing frees the
    # linker's path only
    pts = ll.dyeDensityAV1(CAGE, SOURCE, 20.0, 4.5, 3.5, 0.9, sourceClearRadius=4.95).points()
    gap = np.linalg.norm(pts[:3].T[:, None, :] - CAGE[:3].T[None], axis=2) - CAGE[3]
    assert gap.min() >= 3.5 - 0.9


def test_min_linker_length_takes_it():
    g = ll.minLinkerLength(CAGE, SOURCE, 20.0, 4.5, 3.5, 0.9, sourceClearRadius=4.95)
    assert np.count_nonzero(np.asarray(g.grid) > 0) > 0
