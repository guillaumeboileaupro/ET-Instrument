# SPDX-License-Identifier: GPL-3.0-only
import contextlib
import hashlib
import importlib.util
import io
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest import mock

import numpy as np

from et_instrument import instrument_evidence

NATIVE = importlib.util.find_spec("et_instrument_rust_native") is not None
BACKEND = "rust" if NATIVE else "reference"


class EvidenceTests(unittest.TestCase):
    def test_command_and_files(self):
        with tempfile.TemporaryDirectory() as root:
            out = Path(root)/"evidence"
            with contextlib.redirect_stdout(io.StringIO()) as stdout:
                self.assertEqual(instrument_evidence.main(
                    [str(out), "--seed", "3", "--backend", BACKEND]), 0)
            evidence = json.loads((out/"evidence.json").read_text())
            self.assertEqual(json.loads(stdout.getvalue()), evidence)
            self.assertEqual(evidence["qualification"], "numerical fixture")
            self.assertEqual({p.name for p in out.iterdir()},
                             set(evidence["files_sha256"]) | {"evidence.json"})
            for name, digest in evidence["files_sha256"].items():
                self.assertEqual(hashlib.sha256((out/name).read_bytes()).hexdigest(), digest)
            # Independent reconstruction from the published components.
            with np.load(out/"noise.npz", allow_pickle=False) as x:
                modes = x["strain_per_m"]*np.sqrt(x["displacement_psd"])[:, None, :]
                expected = modes @ modes.conj().swapaxes(1, 2)
                expected[:, range(3), range(3)] += x["constituent_strain_psd"].sum(axis=0)
                np.testing.assert_allclose(x["strain_csd"]*1e48, expected*1e48, rtol=1e-12, atol=1e-12)
            with np.load(out/"samples.npz", allow_pickle=False) as x:
                np.testing.assert_array_equal(
                    x["strain_samples"], x["instrument_samples"]+x["environment_samples"])
            first = {p.name: p.read_bytes() for p in out.iterdir()}
            instrument_evidence.write(Path(root)/"again", 3, BACKEND)
            self.assertEqual(first, {p.name: p.read_bytes()
                                     for p in (Path(root)/"again").iterdir()})
            with self.assertRaises(FileExistsError):
                instrument_evidence.write(out, 3, BACKEND)

    def test_null_leakage_grows_from_zero(self):
        _, evidence = instrument_evidence.build(1, BACKEND)
        ratio = evidence["measurements"]["null_to_active_response_power"]
        self.assertLess(ratio[0], 1e-30)
        self.assertTrue(np.all(np.diff(ratio) > 0))
        self.assertGreater(ratio[-1], 1e-6)

    def test_seeds_and_backends(self):
        for seed in range(5):
            checks = instrument_evidence._noise(seed)[2]
            self.assertTrue(all(value <= limit for value, limit in checks.values()), seed)
        for seed in (-1, 1.5, True, 2**53):
            with self.assertRaises(ValueError):
                instrument_evidence.build(seed, "reference")
        with self.assertRaises(ValueError):
            instrument_evidence.build(1, "other")
        if os.environ.get("ET_REQUIRE_RUST") == "1":
            self.assertTrue(NATIVE)
        if NATIVE:
            self.assertIn("native_path_oracle_error",
                          instrument_evidence.build(1, "rust")[1]["checks"])

    def test_wrong_coupling_phase_is_reported(self):
        real = instrument_evidence.DisplacementDriver.from_velocity_asd

        def conjugated(name, axis, velocity, transfer):
            return real(name, axis, velocity, transfer.conj())

        with mock.patch.object(instrument_evidence.DisplacementDriver,
                               "from_velocity_asd", conjugated):
            evidence = instrument_evidence.build(1, BACKEND)[1]
        self.assertFalse(evidence["passed"])
        for name in ("noise_covariance_oracle_error",
                     "measured_coupling_delay_max_standard_errors"):
            self.assertFalse(evidence["checks"][name]["passed"])
        self.assertTrue(evidence["checks"]["low_frequency_tensor_error"]["passed"])


if __name__ == "__main__":
    unittest.main()
