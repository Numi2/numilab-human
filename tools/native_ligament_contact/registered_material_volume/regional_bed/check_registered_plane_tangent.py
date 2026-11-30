"""Compare the native registered-face stiffness against a finite difference of GPU force."""

import argparse
import json
from pathlib import Path
import numpy as np
from registered_plane_tangent import measure_plane


def test(helper, library):
    ref = np.array(
        [[0.0, 0.0, 0.0], [0.01, 0.0, 0.0], [0.0, 0.01, 0.0], [0.0, 0.0, 0.001]]
    )
    n = np.array([0.0, 0.0, 1.0])
    cells = np.array([[0, 1, 2, 3]])
    face = np.array([[0, 1, 2]])
    direction = np.array([0.4, -0.1, 0.8, 0.0])
    results = []
    for label, z in [
        ("inside", [4.0, 5.0, 6.0]),
        ("clipped", [4.0, 9.0, 13.0]),
        ("separated", [12.0, 13.0, 15.0]),
    ]:
        x = ref.copy()
        x[:3, 2] = np.array(z) * 1e-6

        def measure(delta):
            return measure_plane(
                helper,
                library,
                ref,
                x + delta * direction[:, None] * n,
                cells,
                face,
                np.full(4, 0.001),
                n,
                0.0,
                1e-5,
                1e-5,
            )

        K, data = measure(0.0)
        h = 1e-9
        slope = (measure(-h)[1]["force_N"] - measure(h)[1]["force_N"]) / (2 * h)
        expected = float(np.sum(K @ direction))
        relative = abs(slope - expected) / max(abs(slope), 1.0)
        results.append(
            dict(
                case=label,
                **data,
                predicted_N_per_m=expected,
                differenced_N_per_m=slope,
                relative_error=relative,
            )
        )
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("helper", type=Path)
    parser.add_argument("metal_library", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = test(args.helper, args.metal_library)
    args.output.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    if (
        [r["active_nodes"] for r in data] != [3, 3, 0]
        or [r["off_diagonal_entries"] for r in data] != [6, 6, 0]
        or any(r["relative_error"] >= 0.01 for r in data)
    ):
        raise SystemExit(
            "Registered GPU face stiffness disagrees with its force derivative"
        )
