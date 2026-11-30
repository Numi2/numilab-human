#include "matter_kernels.metal"

using namespace numi_matter_metal;
kernel void make_bed_test_state(device const float4* input [[buffer(0)]],
                                device NMFEMNodeStateGPU* nodes [[buffer(1)]],
                                uint i [[thread_position_in_grid]]) {
    NMFEMNodeStateGPU node={};
    node.positionAndMass=input[i];
    node.velocityAndInverseMass=float4(0,0,0,1.f/input[i].w);
    nodes[i]=node;
}
kernel void test_live_bed_rows(constant NMPrimalContactArguments& contact [[buffer(0)]],
                               device const NMFEMNodeStateGPU* nodes [[buffer(1)]],
                               device const NMFEMNodeStateGPU* accepted [[buffer(2)]],
                               device const float4* direction [[buffer(3)]],
                               device float4* records [[buffer(4)]],
                               constant float2& params [[buffer(5)]],
                               uint i [[thread_position_in_grid]]) {
    float4 plane=direction[0];
    // Each fixture triangle has three private corner rows. Preserve each corner's
    // global dual area and mass so the owner returns the same triangle contribution.
    float3 row = registeredPlaneRow(contact,i,params.y,params.x,nodes,plane.xyz,plane.w,accepted,true);
    uint slot = contact.planeRanges[i].x;
    float2 neighbors = contact.planeOffDiagonal[slot];
    records[i] = float4(row.x,row.y,neighbors);
}
