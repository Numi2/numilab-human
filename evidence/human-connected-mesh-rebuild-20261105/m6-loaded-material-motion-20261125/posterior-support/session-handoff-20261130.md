# Supported Human on SSH Numi, 30 November 2026

The [right forearm repair](right-ulna-physical-repair.md) clears 467 local crossing pairs on the prepared surfaces. It records the two-step native limit and the mass still to be placed before integrating those surfaces.

[The later native measurements](deep-posterior-load-20261130.md) show that the existing pelvic patch transfers 0.25 N in motion and identify the exact right-ulna component that restricts the third step. That report contains the current restart decision and evidence.

The dense scene is still falling under gravity at the end of its two-step opening test. This session identified a registration defect inside the right forearm and measured how a small physical change in posterior skin affects the bed and skeleton. The installed dense launch remains the reference for developing the load path. The earlier supported comparator ran 60 seconds at 0.10443×, with 11 breaths and 70 cardiac cycles. It omits the dense skin/fat and ligament model. [Measurements and hashes](posterior-load-and-ulna-20261130.json) · [Previous qualification and recovery](session-handoff-20261126.md)

## What changed

The tissue audit now measures how much dermis and adipose occupies any selected closed cortical bank, with source-cell, mass and first-moment accounting. Its original pelvic calculation reproduced the same per-cell ledger. The opening stiffness measurement can now use the native Metal bed law on registered exterior triangles. It retains the coupling between all three triangle corners, lets the tissue move against the bed, and checks force and work balance. Previously the estimate fixed every corner with a positive recorded reaction, even when its own location lay above the contact band. These changes apply to registration and measurement. The dynamics in both trials came from the same solver and material laws.

On the M6 the contact tangent agreed with independent finite differences of the native force to 0.048% on a fully active triangle and 0.018% on a clipped triangle. A separated face returned zero reaction. The full measurement found 39 active triangles on a surface of 152,261. With the existing frozen skeletal contact directions, the estimated bed-normal stiffness fell from 1,214 to 982 N/m. This is a small-displacement estimate for a common skeletal translation. The 953 N opening zero-velocity bed-law evaluation and the 10.99 N native root-average force sample refer to different states and times. Neither certifies equilibrium.

## What the native experiment measured

A reversible registration change lifted the highest-loaded outer skin node by 3 µm on the fixed bed. It moved three connected nodes shared by 47 skin/fat cells. Reference geometry, cell mass, tissue laws, anchors, gravity, controller and pleural-pressure settings were retained. Preparation checked the active bed node identities, minimum gap, cell validity and affected crossing identities before launch.

| Native measurement | Dense control | 3 µm lift |
| --- | ---: | ---: |
| Accepted physical time | 15.625 µs | 15.625 µs |
| Mean bed reaction in final root | 10.99184 N | 3.65542 N |
| Terminal skin-to-skeleton force along the bed normal | 1.437550888 N | 1.437550755 N |
| Skeletal acceleration along the bed normal | −9.79827 m/s² | −9.79866 m/s² |
| End-to-end wall time | 233.70 s | 240.90 s |

At the matched accepted endpoint both cases had the same 6,568 transverse wall–cortex triangle pairs across the 185 banks tested. The pair file is byte-identical. Both had zero inverted or tiny cells, five low-shape skin cells and 35 low-shape fat cells. The 22 respiratory, cardiac and gas comparison fields agreed at both snapshots. Ten of 128 opening generalized FEM loads and three of three subsequent translational components changed beyond the existing equivalence tolerance. The trial changed the applied physical load. These two steps cannot establish a breath, heartbeat, settled load transfer or sustained speed.

## Where the registration fails

Material node 110318 is on the bonded inner-skin/fat interface at the right ulna (body 42, bank 14). It already lay 2.575 mm inside at opening and 2.574 mm inside at the accepted endpoint. Outer skin in the traced neighborhood cleared the cortex. Clipping the complete accepted material against this bone measured **0.811 g of skin and 1.452 g of fat inside it**, across 812 and 1,968 cells respectively. The compiler donor frame places the traced point 6.538 mm outside. Replaying the full source coordinates against the opening skeleton raised global opening crossings from 5,766 to 23,658.

A local constitutive fit cleared that point but inverted 51 cells, added 107 transverse pairs and cleared 80. A clearance-constrained fit preserved cell validity but removed zero pairs. Both proposals and the rejected moving-bed experiment are archived. No proposed forearm geometry was installed.

## Reproduce the measurements

Run the following on Numi with the existing Human preparation Python environment. Set `CONTROL` to the dense control directory, `STUDY` to the restored archive root, and `OUTPUT` to a fresh scratch directory. The selected Python environment must include the existing CGAL bindings. The calibrated Metal library and command-line runner are both in the archive.

```sh
volume=tools/native_ligament_contact/registered_material_volume
mkdir -p "$OUTPUT/ulna"
export PYTHONPATH="$volume:$volume/support_observation:${PYTHONPATH:-}"
python "$volume/audit_pelvic_material_overlap.py" "$CONTROL" "$OUTPUT/ulna" --cortical-bank 42 14
python "$volume/regional_bed/solve_connected_normal_transfer.py" "$CONTROL" "$OUTPUT/opening.json" \
    --registered-plane-probe "$STUDY/replay-tools/check-metal" "$STUDY/plane-kernel/plane.metallib"
```

Use a new output directory. The accepted control and its shared launch-pinned inputs must be present on Numi. The library uses the same registered plane contact implementation as the native simulation. The stiffness solve runs during offline analysis.

## Restart and decision

From the Human checkout on SSH Numi, run `bash scripts/run_resting_human_on_numi.sh --check` for the dense case. The regional comparison uses `~/bin/numi-human-resting --check`. To reproduce the new measurements, restore the private archive and verify its SHA-256 manifest. The dense control is `tissue-separated-motion`; the paired trial is `registered-layer-load-20261130/posterior-probe` under the same `whole-body-start` directory. The archive includes the exact launch, companion build commands, native captures, failed fits and the tested GPU helper. [Verified archive](https://github.com/Numi2/workstation-checkpoint-archive/releases/tag/numi-human-posterior-load-20261130)

1. Make a posterior support region carry a known share of skeletal weight in settled motion. Use the measured deformable bed operator and existing anatomical attachments. Compare bed reaction, force reaching the skeleton and skeletal acceleration at the same accepted times as the load approaches equilibrium. The opening response is sensitive to micrometre changes in skin position while skeletal support is about 1.44 N against an estimated 812 N requirement at this pose. This provides a quantitative test for choosing a regional model.
2. Rebuild the forearm's *inner* material boundary in the occupied volume, keeping outer skin and true attachments. Use the per-cell overlap ledger to reassign the 2.264 g and its first moments to their original material owners. Reject any cavity that introduces neighboring crossings or low-quality cells before an expensive native run.
3. A dense two-step trial took 86.06 s in body dynamics and 240.90 s end to end. Keep the 16-second motion and 0.1× gates open until the same physical configuration meets both. The 330-second baseline and intervention follow stable, supported motion. The regional comparator demonstrates a route to longer coupled runs, but the required dense-to-regional agreement in forces, deformation and support is still open.


## Storage and readiness

Restored all 142 study files from an independent GitHub release download. Four older captures totaling 1.29 GB were restored and verified from their existing releases before removing their local copies. Scanning all 59 published launch profiles found zero references to the removed paths. Removed 7.84 GB of Git downloads after checking both branch trees against an independent GitHub clone, retaining the resident files, verifying repository connectivity and retrieving sample objects by hash. Numi reported 18.0 GiB free immediately afterward. Both native launcher checks passed. [Recovery and storage receipts](session-storage-20261130.json)
