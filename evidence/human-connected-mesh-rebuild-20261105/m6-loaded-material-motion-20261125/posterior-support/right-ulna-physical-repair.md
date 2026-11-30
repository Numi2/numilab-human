# Right forearm registration on SSH Numi, 30 November 2026

At the second accepted native pose, the original right ulna intersects the skin and fat at 467 triangle pairs. Rebuilding the local boundaries removed all 467. The rebuilt surfaces also cleared the ulna in the opening pose. They still need a mass-conserving volume mesh before they can carry forces in the native scene. The installed dense scene remains at its previous physical checkpoint.

## What passed

The repair follows the registered ulna (body 42, bank 14). Each surface point carries weights on original tissue nodes. Both poses use the same weights. All 1,256 shared interface points use identical node weights. All 2,135 shared triangles match on the same source faces with opposite outward normals. Four checks, covering both captured poses at full precision and as world-space Float32, found zero self-intersections, inverted surface triangles, crossings with the ulna, occupied ulna volume or overlap volume between the two layers. Three diagonal swaps inside their source facets corrected a Float32 fold and two triangles that reversed against their physical parent faces during motion. They preserved vertex positions. Two independent builds reproduced all three array files and the report byte for byte. The 32 µm offset is a numerical clearance.

The nearby-bone audit found two other closed bone meshes with small pre-existing overlaps. Their measured overlap volumes changed by less than 1e-12 mL at each pose. Three neighboring cortical sources lack a closed oriented surface. They had zero triangle crossings with both prepared layers in both poses. Their solid occupancy remains unknown. The rest of the body's earlier 6,568-pair audit still describes the installed scene. Motion between the sampled instants remains unverified.

## Why the live scene still stops

| Native opening trial on Apple M6 | Accepted time | Wall time through rejection | Third-step full-trial volume ratio of first limiting cell |
|---|---:|---:|---:|
| Dense control | 15.625 µs | 275.75 s | 2.53583 |
| Corrected opening fat-cell volumes | 15.625 µs | 276.88 s | 2.53346 |
| Reduced opening force at limiting cells | 15.625 µs | 278.21 s | 2.53544 |

The native volume limit is 2.5. All three trials encountered the same two fat elements, 1295829 and 1297439. Restoring their opening volumes to within 0.007% of reference took under 2.32 µm of node movement. In the force trial, a 20.4% reduction in local opening force still left skeletal acceleration at −9.7981 m/s² along the bed normal. These trials used the original volume topology. Fixing local starting strain alone did not advance motion. The separate cavity candidate has only been replayed on the two native poses.

## Physical integration and next decision

The original registered cortex contains 0.811174 g of dermis and 1.452451 g of adipose at the accepted endpoint. The prepared clearance displaces 0.830368 g of dermis and 1.485106 g of adipose at the opening pose. On existing eligible carrier routes within 70 mm, an optimistic calculation allows at most 0.252994 g of the dermis and 0.097339 g of the adipose to be placed. Even allowing previous carrier allocations to move and ignoring first-moment constraints, at least 0.577374 g and 1.387767 g remain respectively on the tested routes. Four prior fat replacement cells totaling 0.000000467 g had no recorded route in this calculation. A separate trial of additional source-compatible routes also failed to place all the tissue.

Rebuild the connected wrist and forearm tissue **volume** around the verified boundaries. Identify where the displaced dermis and fat can go using their source thickness, density ranges and registered attachments. Allow the outer surface and neighboring tissue to move where the source and contact evidence support it. Preserve mass and its first moments at both poses. Use positive tetrahedra, check other structures, and rerun the same three-step native comparison before attempting 16 seconds. Supporting the skeleton on the bed remains a separate physical requirement. The earlier 0.10443× supported run used the regional tissue model. Sustained speed for the dense model is still unknown.

## Reproduction and recovery

The starting revision is `12f28480c507f6e8d2e0e68525ef701131bd73a3`. The [measurements and hashes](right-ulna-physical-repair.json) identify the launch, anatomy, accepted pose, original mass allocation and emitted files. The [experiment archive](https://github.com/Numi2/workstation-checkpoint-archive/releases/tag/numi-human-ulna-physical-registration-20261130) contains the native trials and mass-route studies. Its independently restored `ulna-registered-boundaries-final.zip` holds the final reproducible surfaces, verification results and source snapshot. The earlier motion archive contains 465 verified files. Shared control inputs are pinned in the launch and described in the [preceding handoff](deep-posterior-load-20261130.md).

After verifying the motion archive, cleanup retired 994,274,480 bytes of superseded native outputs. The installed dense scene passed all 556 input identity checks.

From the Numi Human checkout on SSH Numi, use the existing preparation environment and the matched control capture. The destination must be a new output directory.

```bash
root="$HOME/Work/numi-human-supported-shoulder-085/force-route-086/connected-forearms-087/nonlinear-release/whole-body-start"
tools_dir="tools/native_ligament_contact/registered_material_volume"
py="$HOME/numi-human-prep-venv-20261005/bin/python"
export PYTHONPATH="$HOME/Work/numi-human-connected-surface-069/D/connected-obstacle-207/authoring-deps"
"$py" "$tools_dir/audit_pelvic_material_overlap.py" "$root/tissue-separated-motion" "$root/replay-ulna32" --cortical-bank 42 14 --prepare-cavity-um 32
bash scripts/run_resting_human_on_numi.sh --check
```
