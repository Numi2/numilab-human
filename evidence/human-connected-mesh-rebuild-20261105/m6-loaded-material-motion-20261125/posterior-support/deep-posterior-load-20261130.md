# Posterior force transfer and the third-step rejection

SSH Numi’s Apple M6 transferred a controlled load from deep adipose to the pelvis and both femurs in the complete native scene. With 0.250000 N requested, the measured additional skeletal reaction was 0.249998 N on the first evaluation and 0.249994 N on the second. The unchanged scene and the lightly loaded scene both rejected step three. The right forearm contains a connected registration defect at the cells that restrict that step. The dense body is still falling.

## What the live model did

| Matched opening test | Control | Small compression | Stronger compression |
|---|---:|---:|---:|
| Additional deep-fat reaction requested, N | 0 | 0.062500 | 0.250000 |
| Last deep-fat skeletal reaction, N | 0.000569 | 0.063067 | 0.250563 |
| Mean bed reaction in last root, N | 10.99184 | 10.97672 | 10.94418 |
| Skeletal acceleration along bed normal, m/s² | −9.79827 | −9.79730 | −9.79526 |
| Accepted physical time, µs | 15.625 | 15.625 | 15.625 |
| Body time / launch-to-exit, s | 85.49 / 233.70 | 87.25 / 235.88 | 86.46 / 233.28 |

The preparation changed the opening coordinates of 479 interior tissue nodes in the stronger test. The largest displacement was 0.321 mm. The experiment used identical outer-skin coordinates, rest geometry, mass allocation, gravity, support surface, attachment sites and physiological settings. The preparation constraints were released before native stepping. The impulse came from stored tissue deformation. Establishing sustained transmission of an externally applied bed load requires a separate motion test.

The stronger run closed the measured sum of tissue and skeletal forces to 1.20 × 10⁻⁷ N. A separate Metal test on the recorded opening pose checked all 91 nodal forces and three skeletal wrenches, closing total moment to 5.88 × 10⁻¹⁰ N·m. Independent nonlinear adipose and muscle-interior calculations predicted 0.251286 N additional normal reaction. The nodal-force discrepancy was 0.71%. At 0.5 N the discrepancy exceeded the 1% criterion. A fresh preparation reproduced the exact stronger opening file.

Both compressed cases retained the control’s 6,568 crossing identities over all 185 tested cortical banks. At their accepted endpoints the tissue had zero inverted cells, 5 low-shape skin cells, 35 low-shape fat cells, 7 fat cells outside the volume interval, and 203 skin and 301 fat cells outside the principal-stretch interval. Under the stronger load, 6 of 128 opening generalized force components and all three translational components at the subsequent sample changed beyond the unchanged-run comparison tolerance. All 22 reported physiology fields agreed at matched snapshots. Variable pleural pressure and Brain feedback were enabled. The short prefix cannot verify a complete breath or heartbeat. End-to-end speed for the stronger case was **6.70 × 10⁻⁸×** over this cold opening, including initialization. Sustained dense-scene speed is unknown.

## Why further compression here cannot settle the body

With the skeleton, outer skin and perimeter of the 30 mm patch fixed during preparation, the maximum possible increase in the live port’s normal reaction is bounded above by **7.90 N**. The calculation allows arbitrary interior directions and relaxes contact and several other constraints. Its 12 successive upper estimates and residual correction are recorded. The optimistic limit is under 1% of the measured 811.45 N skeletal weight. Even with the outer boundary restriction removed, the 106 mL registered adipose source by itself has an upper bound of 67.21 N on absolute resultant force within the declared source strain envelope. Neither bound limits contributions from other tissues, new contact, or other skeletal donors.

## Where motion stops

The matched control rejected the third root after 16 Newton iterations and 580 active linear columns. Its freshly evaluated mechanical residual was 0.021715 against a 0.0000125 threshold. The vascular residual was 5.22 × 10⁻⁸ against 0.00001. The compressed eight-step request accepted two roots and rejected the third with a similar mechanical residual of 0.020936. The stronger 0.25 N case was run for two roots.

In the control, two adipose tetrahedra restricted the final full Newton proposal. For global cell 1295829 the trial predicted 2.53583 times reference volume from a candidate already at the 2.5 limit. The geometry check allowed 2.98 × 10⁻⁸ of that direction. After deformable contact limiting, the final fraction was 1.86 × 10⁻⁹. Both limiting tetrahedra are wholly inside the right ulna in the last accepted frame. Their material rows are 1292514 and 1294124. Their reference minimum altitudes are 1.74 µm and 6.57 µm. They lie about 114 mm from the nearest gluteal port. The matched control establishes that this rejection also occurs without the preload.

The exact clipping ledger puts both cells in **one face-connected component of 2,780 cells and 767 nodes**. Inside the bone lie 0.811 g of dermis and 1.452 g of adipose. The archive includes the component membership, per-cell occupied mass, accepted and opening cortical distances, and native line-search witnesses. The forearm overlap and the inadequate posterior footprint are independently evidenced problems. Correcting the overlap may allow a longer release. It cannot supply the missing bed reaction.

## Restart and engineering decision

1. Restore the occupied-ulna component and matched control on Numi. Rebuild the registration across the connected forearm volume, with a surrounding ring extending to valid tissue. Conserve the source skin and fat masses, restore their positions outside the ulnar cortex, retain the external surface and attachments where valid, and regenerate affected material ancestry. Check first moments, layer thickness, both bone banks, cell shape and actual load response through step three. Earlier single-point fits either inverted cells or removed zero crossings.
2. Use the existing sustained regional simulation to identify how bed load is split across the posterior body. Couple the dense skin, fat and muscle in regions with enough contact area to transfer those measured loads. Test one region’s external bed impulse against tissue momentum change and skeletal reaction after release. An opening preload alone provides no such qualification.
3. Repeat the current matched opening, then extend only a passing dense scene. The delivery gate remains 16 seconds with real support, variable pleural pressure, zero erroneous crossings and at least 0.1× end to end. The 60-second regional result at 0.10443× remains a comparator with different tissue resolution. Five-minute resting and intervention measurements remain outstanding.

Run `bash scripts/run_resting_human_on_numi.sh --check` in the Numi Human checkout for the canonical dense launch. The private archive contains the exact two-step launches, binaries and headers for the variants, the failed longer trials, receipts, and the preparation and analysis commands. Shared inputs are identified by the parent launch and associated hashes. To reproduce the stronger pose with the existing preparation environment, put the registered-volume, regional-bed and support-observation directories on the Python path along with the existing geometry dependencies and the repository’s tools/native_ligament_contact/registered_digit_material directory, then run the following on Numi.

```sh
python "$VOLUME/regional_bed/prepare_gluteal_load_test.py" "$CONTROL" "$NEW_PREPARATION" \
  --nonlinear-muscle-atlas "$MUSCLE_ATLAS" --protect-witness-cells
python "$RESTORED/run_prepared_bed.py" "$CONTROL" "$NEW_PREPARATION" "$NEW_RUN"
```

Independent downloads restored 261 experimental files and 4 historical viewer files. All member hashes matched. Ten recoverable exports totaling 3.23 GB of logical data were retired across the two cleanup passes. Numi reported 22.7 GiB free immediately after the last cleanup. The canonical dense launch and the stronger two-step trial remain present.

[Measured results and hashes](deep-posterior-load-20261130.json) · [Recovery and cleanup](deep-posterior-recovery-20261130.json) · [Private native evidence](https://github.com/Numi2/workstation-checkpoint-archive/releases/tag/numi-human-deep-port-load-20261130)
