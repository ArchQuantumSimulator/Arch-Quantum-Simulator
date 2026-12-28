import unittest

if __package__:
    from .reader import PathPlan, Reader, _single_layer, _sparse_signed, wid
else:
    from reader import PathPlan, Reader, _single_layer, _sparse_signed, wid


class SingleLayerTests(unittest.TestCase):
    def test_signed_paths(self):
        _, gates = wid._parse("""OPENQASM 3; qubit[5] q;
            x q[3]; cz q[3],q[1]; h q[1]; h q[4]; h q[2];
            ccx q[1],q[4],q[0]; z q[0]; cx q[0],q[3];
            ccz q[3],q[2],q[1]; x q[4];""")
        for start in range(32):
            lookup, power = _single_layer(gates, start)
            state, expected = _sparse_signed(gates, start)
            self.assertEqual(power, expected)
            for x in range(32):
                self.assertEqual(lookup(x), state.get(x, 0))

    def test_interference_requires_a_sum(self):
        for middle in ("", "z q[0];", "rx(0.3) q[0];"):
            _, gates = wid._parse(f"qubit[1] q; h q; {middle} h q;")
            self.assertIsNone(_single_layer(gates, 0))

    def test_wide_register(self):
        reader = Reader("qubit[60] q; h q; ccx q[0],q[1],q[2];", 4)
        self.assertEqual(reader.read(3)["exact"], dict(numerator="-1", power=60))
        self.assertEqual(reader.read(7)["exact"], dict(numerator="1", power=60))


def routed_state(n, gates, start):
    """Independent small state vector on physical sites, including router SWAPs."""
    from cmath import exp
    from math import cos, pi, sin, sqrt

    state = [0j] * (1 << n)
    state[start] = 1
    phases = {"s": 1j, "sdg": -1j, "t": exp(1j*pi/4), "tdg": exp(-1j*pi/4)}
    for _, op, qs, angle in wid._layers(n, gates)[2]:
        # Tests use one symbolic angle and one angle in radians.
        theta = pi/4 if angle == "pi/4" else float(angle or 0)
        c, s = cos(theta/2), sin(theta/2)
        out = [0j] * len(state)
        for x, z in enumerate(state):
            a, b = [(x >> q) & 1 for q in qs] + [0] * (2 - len(qs))
            y = x ^ (1 << qs[0])
            if op == "h":
                out[y] += z / sqrt(2)
                out[x] += (-z if a else z) / sqrt(2)
            elif op in ("sx", "sxdg"):
                i = 1j if op == "sx" else -1j
                out[x] += z*(1+i)/2
                out[y] += z*(1-i)/2
            elif op in ("rx", "ry"):
                out[x] += z*c
                out[y] += z*s*(-1j if op == "rx" else (-1 if a else 1))
            elif op in ("x", "y"):
                out[y] += z if op == "x" else z*1j*(-1)**a
            elif op in ("cx", "cy"):
                out[x ^ (a << qs[1])] += z if op == "cx" or not a else z*1j*(-1)**b
            elif op == "swap":
                out[y ^ (1 << qs[1]) if a != b else x] += z
            elif op in ("id", "z", "cz"):
                out[x] += -z if a and (op == "z" or op == "cz" and b) else z
            elif op in phases:
                out[x] += z * phases[op]**a
            else:
                phase = {"p": a, "u1": a, "cp": a*b, "cu1": a*b, "rz": a-.5,
                         "crz": a*(b-.5), "rzz": (a ^ b)-.5}[op]
                out[x] += z * exp(1j*theta*phase)
        state = out
    return state


class RoutedTests(unittest.TestCase):
    def check_routed(self, source, start):
        n, gates = wid._parse(source)
        expected = routed_state(n, gates, start)
        reader = Reader(source, start)
        self.assertTrue(reader.path or reader.single)
        for x, z in enumerate(expected):
            row = reader.read(x)
            self.assertIs(row, reader.read(x))
            self.assertLess(abs(complex(*map(float, row["parts"])) - z), 1e-12, (source, start, x))
            self.assertAlmostEqual(float(row["full"][3]), abs(z)**2, places=12)
            if "exact" in row:
                exact = row["exact"]
                coeffs = exact.get("coefficients", [exact.get("numerator")])
                value = sum(int(a) * (1j ** (j/2)) for j, a in enumerate(coeffs))
                self.assertLess(abs(value * 2**(-exact["power"]/2) - z), 1e-12)
        self.assertNotIn("ring", vars(reader))

    def test_every_gate(self):
        from random import Random
        rng = Random(238)
        for angle in ("pi/4", "-0.375"):
            for _ in range(12):
                ops = sorted(wid._GATES)
                rng.shuffle(ops)
                source = "qubit[5] q; h q; barrier q;"
                for op in ops:
                    arity = 3 if op in wid._TRIPLE else 2 if op in wid._PAIR else 1
                    operands = ",".join(f"q[{q}]" for q in rng.sample(range(5), arity))
                    param = f"({angle})" if op in wid._ANGLES else ""
                    source += f"{op}{param} {operands};"
                self.check_routed(source + "h q; measure q;", rng.randrange(32))

    def test_swaps_and_controls(self):
        source = """qubit[5] q; h q[0]; swap q[0], q[3]; h q[1]; x q[1];
            cswap q[1],q[3],q[4]; cy q[4],q[0]; ccx q[3],q[0],q[2];
            barrier q; swap q[1], q[4]; tdg q[3]; ccz q[0],q[2],q[3];"""
        for start in range(32):
            self.check_routed(source, start)
        self.assertEqual(Reader(source).read(0)["path"]["hidden"], 0)

    def test_repeated_layers_on_wide_ring(self):
        n = 96
        source = f"qubit[{n}] q; h q;" + "".join(
            f"cz q[{j}], q[{(j+1)%n}];" for j in range(n)) + "h q;"
        reader = Reader(source)
        self.assertEqual(reader.read(0)["exact"], dict(numerator="1", power=n-2))
        self.assertEqual(reader.read(1)["exact"], dict(numerator="0", power=0))
        self.assertEqual(reader.read(0)["path"], dict(hidden=n, width=0, cuts=0, quadratic=1))
        self.assertNotIn("ring", vars(reader))

    def test_raw_candidates_and_bounds(self):
        source = "qubit[3] q; h q[1]; cx q[1],q[0];"
        self.assertEqual(Reader(source).candidates, (0, 3))
        self.assertTrue(Reader(source, raw=True).read(0)["raw"])
        with self.assertRaises(ValueError):
            Reader(source, start=8)
        with self.assertRaises(ValueError):
            Reader(source).read(-1)

    def test_hadamard_readout(self):
        # H on the output alone changes the basis. Transforming the bra too
        # recovers each amplitude, including its complex phase.
        source = "qubit[4] q; h q; t q[2]; cx q[0],q[2]; h q[0]; cy q[2],q[1];"
        initial, transformed = Reader(source, 5), Reader(source + "h q;", 5)
        def amplitude(reader, x):
            return complex(*map(float, reader.read(x)["parts"]))
        self.assertNotEqual(amplitude(initial, 0), amplitude(transformed, 0))
        for x in range(16):
            recovered = sum((-1)**((x & y).bit_count()) * amplitude(transformed, y)
                            for y in range(16)) / 4
            self.assertLess(abs(amplitude(initial, x) - recovered), 1e-12)

    def test_quadratic_phases(self):
        from random import Random
        rng = Random(128)
        for _ in range(16):
            source = "qubit[5] q; h q;"
            for _ in range(40):
                op = rng.choice("x y z h h sx sxdg s sdg cx cx cz cy swap".split())
                qs = rng.sample(range(5), 2 if op in wid._PAIR else 1)
                source += op + " " + ",".join(f"q[{q}]" for q in qs) + ";"
            self.check_routed(source + "h q;", rng.randrange(32))

    def test_dense_single_t(self):
        # A single T splits the otherwise quadratic phase into just two sums.
        n = 62
        source = f"qubit[{n}] q; h q; t q[0];" + "".join(
            f"cz q[{i}],q[{j}];" for i in range(n) for j in range(i)) + "h q;"
        row = Reader(source).read(0)
        self.assertEqual(row["path"], dict(hidden=n, width=0, cuts=1, quadratic=1))
        self.assertEqual(row["exact"], dict(numerator="-1", power=n))
        self.assertEqual(row["pins"], 0)

    def test_slices_include_both_signs(self):
        source = "qubit[6] q; h q; t q;" + "".join(
            f"cz q[{i}],q[{j}];" for i in range(6) for j in range(i)) + "h q;"
        n, gates = wid._parse(source)
        plan = PathPlan(wid, n, gates, 21, max_width=2)
        self.assertEqual(plan.cuts, 3)
        self.assertEqual(plan.width, 2)
        state = routed_state(n, gates, 21)
        for x in list(range(64)) + [3, 41, 0]:
            z = wid._z_to_complex(plan.read(x), plan.denom, plan.power)
            self.assertLess(abs(z - state[x]), 1e-12)

    def test_independent_sums(self):
        source = "qubit[5] q; h q; s q[1]; cx q[0],q[1]; ry(-0.375) q[2]; t q[3]; cz q[3],q[4]; h q;"
        self.check_routed(source, 19)
        plan = Reader(source, 19).path
        self.assertTrue(plan.quadratic and plan.tables)

    def test_verified_wrapper_and_clean_scratch(self):
        wrapper = dict(marked="1", width=4, data=2, iterations=1)
        reader = Reader('qubit[2] q; h q; swap q[0],q[1];', wrapper=wrapper)
        self.assertEqual(float(reader.read(1)["full"][3]), 1)
        self.assertEqual(float(reader.read(0)["full"][3]), 0)
        self.assertEqual(float(reader.read(5)["full"][3]), 0)
        self.assertTrue(reader.read(5)["path"]["wrapped"])

    def test_numerical_rotation_is_not_labeled_exact(self):
        reader = Reader("qubit q; ry(0.312) q;")
        self.assertNotIn("exact", reader.read(1))
        self.assertEqual(reader.read(1)["pins"], 0)
