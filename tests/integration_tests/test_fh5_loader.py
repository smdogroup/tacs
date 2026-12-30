"""
Test reading f5 files with TACS.FH5Loader.

The valid files are written by TACS.ToFH5 and the invalid ones are damaged copies of them. That the data read back is what
TACS wrote is checked for many element types by test_write_solution in pytacs_analysis_base_test.py. The layout of an f5
file is described in TACSFH5File::writeZoneData.
"""

from __future__ import annotations

import os
import tempfile
import unittest
from collections.abc import Callable, Iterator
from contextlib import contextmanager
from typing import NamedTuple

import numpy as np
from mpi4py import MPI

from tacs import TACS, constitutive, elements, pytacs

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
BDF_FILE = os.path.join(BASE_DIR, "./input_files/debug_plate.bdf")
# Two unit cubes side by side in y, filling the box from the origin to HEXA_BOX
HEXA_BDF_FILE = os.path.join(BASE_DIR, "./input_files/two_hexs.bdf")
HEXA_BOX = (1.0, 2.0, 1.0)

INT_SIZE = np.dtype(np.intc).itemsize

# Bytes per value of each zone data type that TACS writes
ITEM_SIZES = {TACS.FH5_INT: INT_SIZE, TACS.FH5_FLOAT: np.dtype(np.single).itemsize}

# Positions of the integers at the start of each zone
TYPE_FIELD = 0
NUM_ROWS_FIELD = 1
NUM_COLUMNS_FIELD = 2
NUM_HEADER_FIELDS = 5

ALL_ZONES = (
    TACS.OUTPUT_CONNECTIVITY
    | TACS.OUTPUT_NODES
    | TACS.OUTPUT_DISPLACEMENTS
    | TACS.OUTPUT_STRESSES
)
STRESS_NAME = "sx0"


def elemCallBack(dvNum, compID, compDescript, elemDescripts, globalDVs, **kwargs):
    """Isotropic aluminium shell."""
    prop = constitutive.MaterialProperties(rho=2800.0, E=70e9, nu=0.3, ys=400e6)
    con = constitutive.IsoShellConstitutive(prop, t=0.01, tNum=dvNum)
    transform = elements.ShellRefAxisTransform(np.array([0.0, 1.0, 0.0]))
    return elements.Quad4Shell(transform, con)


def solidElemCallBack(dvNum, compID, compDescript, elemDescripts, globalDVs, **kwargs):
    """Linear elastic hexahedron."""
    prop = constitutive.MaterialProperties(rho=2700.0, E=70e9, nu=0.3, ys=270e6)
    model = elements.LinearElasticity3D(
        constitutive.SolidConstitutive(prop, t=1.0, tNum=dvNum)
    )
    return elements.Element3D(model, elements.LinearHexaBasis())


@contextmanager
def silence_stderr() -> Iterator[None]:
    """Hide what the C++ code prints to stderr, which Python's own redirection cannot do."""
    saved = os.dup(2)
    with open(os.devnull, "w") as devnull:
        os.dup2(devnull.fileno(), 2)
    try:
        yield
    finally:
        os.dup2(saved, 2)
        os.close(saved)


class Zone(NamedTuple):
    """Positions in an f5 file of the start of a zone's header, the start of its data and the end of its data."""

    header: int
    data: int
    end: int


def find_zones(raw: bytes) -> dict[str, Zone]:
    """Return the position of every zone in a valid f5 file by name, without the time in the names of the results."""

    def read_ints(position: int, count: int) -> list[int]:
        return np.frombuffer(raw, np.intc, count, position).tolist()

    # Skip the component names
    position = INT_SIZE
    for _ in range(read_ints(0, 1)[0]):
        position += INT_SIZE + read_ints(position, 1)[0]

    zones = {}
    while position < len(raw):
        data_type, num_rows, num_columns, name_size, variables_size = read_ints(
            position, NUM_HEADER_FIELDS
        )
        name_start = position + NUM_HEADER_FIELDS * INT_SIZE
        name = raw[name_start : name_start + name_size - 1].decode()
        data = name_start + name_size + variables_size
        end = data + num_rows * num_columns * ITEM_SIZES[data_type]
        zones[name.split(" t=")[0]] = Zone(position, data, end)
        position = end
    return zones


def set_int(raw: bytes, start: int, index: int, value: int) -> bytes:
    """Return a copy of raw with one entry of the integer array that begins at start replaced."""
    position = start + index * INT_SIZE
    return raw[:position] + np.intc(value).tobytes() + raw[position + INT_SIZE :]


class FH5LoaderTest(unittest.TestCase):
    N_PROCS = 1

    def setUp(self) -> None:
        """Create a plate with random displacements and write it to a valid f5 file."""
        fea_assembler = pytacs.pyTACS(BDF_FILE, MPI.COMM_WORLD)
        fea_assembler.initialize(elemCallBack)
        self.assembler = fea_assembler.assembler

        self.disps = self.assembler.createVec()
        self.disps.getArray()[:] = np.random.default_rng(0).uniform(
            -1.0, 1.0, self.disps.getArray().size
        )
        self.assembler.setVariables(self.disps)

        tmp_dir = tempfile.TemporaryDirectory()
        self.addCleanup(tmp_dir.cleanup)
        self.tmp_dir = tmp_dir.name

        self.valid_file = self.write_f5("valid.f5", ALL_ZONES)
        with open(self.valid_file, "rb") as f5:
            self.valid_bytes = f5.read()

    def write_f5(self, name: str, write_flag: int) -> str:
        """Write the plate to an f5 file with TACS and return its path."""
        path = os.path.join(self.tmp_dir, name)
        writer = TACS.ToFH5(self.assembler, TACS.BEAM_OR_SHELL_ELEMENT, write_flag)
        writer.setComponentName(0, "skin")
        writer.writeToFile(path)
        return path

    def write_bytes(self, contents: bytes) -> str:
        """Write arbitrary contents to a file and return its path."""
        path = os.path.join(self.tmp_dir, "damaged.f5")
        with open(path, "wb") as f5:
            f5.write(contents)
        return path

    def load(self, *paths: str | bytes) -> TACS.FH5Loader:
        """Load one f5 file, or the connectivity from one and the data from another, with a new loader."""
        loader = TACS.FH5Loader()
        loader.loadData(*paths)
        return loader

    def test_nodal_average(self) -> None:
        """Assert that getElementDataAsContinuous averages the element data over the elements that share each node."""
        loader = self.load(self.valid_file)
        conn = loader.getConnectivity()[3]
        names, data = loader.getElementData()
        stress = data[:, names.split(",").index(STRESS_NAME)]

        average = np.bincount(conn, weights=stress) / np.bincount(conn)
        np.testing.assert_allclose(
            loader.getElementDataAsContinuous(STRESS_NAME), average, rtol=1e-4
        )

    def test_separate_files(self) -> None:
        """
        Given one f5 file with only the connectivity and another with only the nodes,
        when they are loaded together,
        then the loader returns the same connectivity and nodes as from a single file, whether the names are str or bytes.
        """
        conn_file = self.write_f5("conn.f5", TACS.OUTPUT_CONNECTIVITY)
        node_file = self.write_f5("nodes.f5", TACS.OUTPUT_NODES)
        expected = self.load(self.valid_file)

        for paths in (
            (conn_file, node_file),
            (os.fsencode(conn_file), os.fsencode(node_file)),
        ):
            with self.subTest(type=type(paths[0])):
                loader = self.load(*paths)
                np.testing.assert_equal(
                    loader.getConnectivity(), expected.getConnectivity()
                )
                np.testing.assert_array_equal(
                    loader.getContinuousData()[1],
                    expected.getContinuousData()[1][:, :3],
                )

    def test_truncation(self) -> None:
        """
        Given a valid f5 file cut short at every possible length,
        when it is loaded,
        then a ValueError is raised, unless the cut is at the end of the connectivity or of a later zone. Those files
        are valid, so they load, return the zones they contain unchanged, and raise a ValueError for the others.
        """
        original = self.load(self.valid_file)
        zones = find_zones(self.valid_bytes)
        getters = {
            "continuous data": "getContinuousData",
            "element data": "getElementData",
        }
        # Figure out which cut lengths leave a valid file
        valid_lengths = {zones[name].end for name in ("connectivity", *getters)}

        with silence_stderr():
            for length in range(len(self.valid_bytes) + 1):
                path = self.write_bytes(self.valid_bytes[:length])
                with self.subTest(length=length):
                    # Invalid files should raise an error
                    if length not in valid_lengths:
                        with self.assertRaises(ValueError):
                            self.load(path)
                        continue

                    # Files cut exactly at a zone end are valid, they're just missing zones
                    loader = self.load(path)
                    np.testing.assert_equal(
                        loader.getConnectivity(), original.getConnectivity()
                    )
                    for zone, getter in getters.items():
                        if zones[zone].end <= length:
                            np.testing.assert_equal(
                                getattr(loader, getter)(), getattr(original, getter)()
                            )
                        else:
                            with self.assertRaises(ValueError):
                                getattr(loader, getter)()

    def test_not_f5(self) -> None:
        """Assert that loading a missing file, an empty file, or a file of arbitrary bytes raises a ValueError."""
        paths = {
            "missing": lambda: os.path.join(self.tmp_dir, "missing.f5"),
            "empty": lambda: self.write_bytes(b""),
            "junk": lambda: self.write_bytes(b"\x07" * 100),
        }
        for name, get_path in paths.items():
            with self.subTest(name), self.assertRaises(ValueError):
                self.load(get_path())

    def test_no_connectivity(self) -> None:
        """Assert that loading a file that TACS wrote without the connectivity raises a ValueError."""
        with self.assertRaises(ValueError):
            self.load(self.write_f5("no_conn.f5", TACS.OUTPUT_NODES))

    def test_no_zones(self) -> None:
        """Assert that loading a file that TACS wrote with every output turned off raises a ValueError."""
        with self.assertRaises(ValueError):
            self.load(self.write_f5("no_zones.f5", 0))

    def test_inconsistent_zones(self) -> None:
        """
        Given f5 files of the right length whose zones contradict each other or have the wrong type or shape,
        when they are loaded,
        then a ValueError is raised, because using them would read or write outside the loader's arrays.
        """
        raw = self.valid_bytes
        num_elems = self.assembler.getNumElements()
        num_nodes = self.assembler.getNumOwnedNodes()
        conn_size = len(self.load(self.valid_file).getConnectivity()[3])
        zones = find_zones(raw)
        comps = zones["components"]
        ptr = zones["ptr"]
        conn = zones["connectivity"]
        elem_data = zones["element data"]
        elem_row_size = (elem_data.end - elem_data.data) // conn_size
        no_comps_columns = set_int(raw, comps.header, NUM_COLUMNS_FIELD, 0)
        fewer_elem_rows = set_int(raw, elem_data.header, NUM_ROWS_FIELD, conn_size - 1)

        empty_ptr = set_int(raw, ptr.header, NUM_ROWS_FIELD, 0)[ptr.header : ptr.data]

        nodes = zones["continuous data"]

        def change_names(zone: Zone, old: bytes, new: bytes) -> bytes:
            """Return raw with old replaced by the equally long new in the variable names of a zone."""
            position = raw.index(old, zone.header, zone.data)
            return raw[:position] + new + raw[position + len(old) :]

        damaged = {
            "nodal name lost": change_names(nodes, b"u,v", b"uav"),
            "nodal name added": change_names(nodes, b"rotx", b"r,tx"),
            "element name lost": change_names(elem_data, b"sx0,", b"sx0a"),
            "empty ptr zone": raw[: comps.header]
            + empty_ptr
            + raw[comps.header : ptr.header]
            + raw[ptr.end :],
            "ptr not from zero": set_int(raw, ptr.data, 0, 1),
            "wrong element type": set_int(
                raw, zones["ltypes"].data, num_elems - 1, TACS.HEXA_ELEMENT
            ),
            "ptr past the end": set_int(raw, ptr.data, num_elems, conn_size + 1),
            "ptr decreasing": set_int(raw, ptr.data, 1, -1),
            "node too large": set_int(raw, conn.data, 0, num_nodes),
            "node negative": set_int(raw, conn.data, 0, -1),
            "no columns": no_comps_columns[: comps.data] + raw[comps.end :],
            "element data too short": fewer_elem_rows[:-elem_row_size],
            "connectivity not int": set_int(
                raw, conn.header, TYPE_FIELD, TACS.FH5_FLOAT
            ),
            "results not float": set_int(raw, nodes.header, TYPE_FIELD, TACS.FH5_INT),
        }
        for name, contents in damaged.items():
            with self.subTest(name), self.assertRaises(ValueError):
                self.load(self.write_bytes(contents))

    def test_mismatched_files(self) -> None:
        """Assert that loading connectivity with results from a mesh that has fewer nodes raises a ValueError."""
        with open(self.write_f5("nodes.f5", TACS.OUTPUT_NODES), "rb") as f5:
            raw = f5.read()
        nodes = find_zones(raw)["continuous data"]
        num_nodes = self.assembler.getNumOwnedNodes()
        row_size = (nodes.end - nodes.data) // num_nodes
        fewer_nodes = set_int(raw, nodes.header, NUM_ROWS_FIELD, num_nodes - 1)[
            :-row_size
        ]
        with self.assertRaises(ValueError):
            self.load(self.valid_file, self.write_bytes(fewer_nodes))

    def assert_all_raise(self, calls: dict[str, Callable[[], object]]) -> None:
        """Assert that every call raises a ValueError."""
        for name, call in calls.items():
            with self.subTest(name), self.assertRaises(ValueError):
                call()

    def data_calls(self, loader: TACS.FH5Loader) -> dict[str, Callable[[], object]]:
        """Return the calls that need nodal or element data."""
        return {
            "getContinuousData": loader.getContinuousData,
            "getElementData": loader.getElementData,
            "getElementDataAsContinuous": lambda: loader.getElementDataAsContinuous(
                STRESS_NAME
            ),
            "computeValueMask": lambda: loader.computeValueMask(
                TACS.QUAD_ELEMENT, STRESS_NAME
            ),
            "getIsoSurfaces": lambda: loader.getIsoSurfaces(
                TACS.QUAD_ELEMENT, 0.0, STRESS_NAME
            ),
            "getUnmatchedEdgesAndFaces": lambda: loader.getUnmatchedEdgesAndFaces(
                TACS.QUAD_ELEMENT
            ),
            "computePlanarMask": lambda: loader.computePlanarMask(
                TACS.QUAD_ELEMENT, (0.0, 0.0, 0.0), (1.0, 0.0, 0.0)
            ),
        }

    def test_nothing_loaded(self) -> None:
        """Assert that asking a loader for anything before a file is loaded raises a ValueError."""
        loader = TACS.FH5Loader()
        calls = self.data_calls(loader)
        calls["getConnectivity"] = loader.getConnectivity
        calls["getComponentName"] = lambda: loader.getComponentName(0)
        self.assert_all_raise(calls)

    def test_data_not_in_file(self) -> None:
        """Assert that asking for nodal or element data raises a ValueError if the file only has the connectivity."""
        loader = self.load(self.write_f5("conn.f5", TACS.OUTPUT_CONNECTIVITY))
        self.assert_all_raise(self.data_calls(loader))

    def test_no_coordinates(self) -> None:
        """Assert that the methods that use node positions raise a ValueError if the file has displacements but no nodes."""
        loader = self.load(
            self.write_f5(
                "disps.f5", TACS.OUTPUT_CONNECTIVITY | TACS.OUTPUT_DISPLACEMENTS
            )
        )
        calls = self.data_calls(loader)
        self.assert_all_raise(
            {
                "getIsoSurfaces": lambda: loader.getIsoSurfaces(
                    TACS.QUAD_ELEMENT, 0.0, "u"
                ),
                "getUnmatchedEdgesAndFaces": calls["getUnmatchedEdgesAndFaces"],
                "computePlanarMask": calls["computePlanarMask"],
            }
        )

    def test_value_mask(self) -> None:
        """Assert that computeValueMask gives the same mask for a nodal variable whether or not the file has element data."""
        flag = TACS.OUTPUT_CONNECTIVITY | TACS.OUTPUT_NODES | TACS.OUTPUT_DISPLACEMENTS
        nodal = self.load(self.write_f5("nodal.f5", flag))
        full = self.load(self.valid_file)
        masks = [
            loader.computeValueMask(TACS.QUAD_ELEMENT, "u", lower=0.0)
            for loader in (nodal, full)
        ]
        np.testing.assert_array_equal(*masks)
        self.assertTrue(masks[0].any())
        self.assertFalse(masks[0].all())

    def test_unnamed_variables(self) -> None:
        """
        Given a file of displacements written for an element type without variable names,
        when it is loaded,
        then there is one name per column, the first is v0, and v0 selects the same elements as u.
        """
        flag = TACS.OUTPUT_CONNECTIVITY | TACS.OUTPUT_DISPLACEMENTS
        path = os.path.join(self.tmp_dir, "unnamed.f5")
        TACS.ToFH5(self.assembler, TACS.SPRING_ELEMENT, flag).writeToFile(path)
        loader = self.load(path)
        names, data = loader.getContinuousData()
        names = names.split(",")

        self.assertEqual(len(names), data.shape[1])
        self.assertEqual(names[0], "v0")
        np.testing.assert_array_equal(
            loader.computeValueMask(TACS.QUAD_ELEMENT, "v0", lower=0.0),
            self.load(self.valid_file).computeValueMask(
                TACS.QUAD_ELEMENT, "u", lower=0.0
            ),
        )

    def test_surfaces(self) -> None:
        """
        Given a file for a box made of two hexahedra,
        when the iso-surface, the unmatched faces and a planar mask are computed,
        then the iso-surface is at the requested x, the faces are those on the outside of the box, and the mask selects
        the elements whose centroids are past the plane.
        """
        fea_assembler = pytacs.pyTACS(HEXA_BDF_FILE, MPI.COMM_WORLD)
        fea_assembler.initialize(solidElemCallBack)
        path = os.path.join(self.tmp_dir, "hexa.f5")
        flag = TACS.OUTPUT_CONNECTIVITY | TACS.OUTPUT_NODES
        TACS.ToFH5(fea_assembler.assembler, TACS.SOLID_ELEMENT, flag).writeToFile(path)
        loader = self.load(path)
        _, _, ptr, conn = loader.getConnectivity()
        nodes = loader.getContinuousData()[1][:, :3]

        iso_points = loader.getIsoSurfaces(TACS.HEXA_ELEMENT, 0.25, "X").reshape(-1, 3)
        self.assertGreater(len(iso_points), 0)
        np.testing.assert_allclose(iso_points[:, 0], 0.25)

        points, _, tris, _ = loader.getUnmatchedEdgesAndFaces(TACS.HEXA_ELEMENT)
        corners = points.reshape(-1, 3)[tris.reshape(-1, 3)]
        # 10 of the 12 faces are outside, each split into 2 triangles that lie flat on a side of the box
        self.assertEqual(len(corners), 20)
        on_side = np.all(corners == 0.0, axis=1) | np.all(corners == HEXA_BOX, axis=1)
        self.assertTrue(on_side.any(axis=1).all())

        centroids = np.array(
            [
                nodes[conn[start:end]].mean(axis=0)
                for start, end in zip(ptr[:-1], ptr[1:], strict=True)
            ]
        )
        mask = loader.computePlanarMask(
            TACS.HEXA_ELEMENT, (0.0, 1.0, 0.0), (0.0, 1.0, 0.0)
        )
        np.testing.assert_array_equal(mask, centroids[:, 1] >= 1.0)
        self.assertEqual(mask.sum(), 1)

    def test_component_out_of_range(self) -> None:
        """Assert that asking for the name of a component that does not exist raises a ValueError."""
        loader = self.load(self.valid_file)
        for index in (-1, loader.getNumComponents()):
            with self.subTest(index=index), self.assertRaises(ValueError):
                loader.getComponentName(index)

    def test_failed_load(self) -> None:
        """
        Given a loader that failed to load because the second of its two files is missing,
        when it is used again,
        then it has no data left from the first file, and it can load a valid file.
        """
        loader = TACS.FH5Loader()
        with self.assertRaisesRegex(ValueError, "missing.f5"):
            loader.loadData(self.valid_file, os.path.join(self.tmp_dir, "missing.f5"))
        with self.assertRaises(ValueError):
            loader.getConnectivity()

        loader.loadData(self.valid_file)
        np.testing.assert_equal(
            loader.getConnectivity(), self.load(self.valid_file).getConnectivity()
        )

    def test_reload(self) -> None:
        """
        Given a loader that has already loaded a file,
        when it is asked to load another,
        then a RuntimeError is raised, because the data of the two files would be mixed, and the first data is unchanged.
        """
        loader = self.load(self.valid_file)
        conn = loader.getConnectivity()
        data = loader.getContinuousData()[1]
        original_data = data.copy()
        with self.assertRaises(RuntimeError):
            loader.loadData(self.valid_file)
        np.testing.assert_equal(loader.getConnectivity(), conn)
        np.testing.assert_array_equal(data, original_data)


if __name__ == "__main__":
    unittest.main()
