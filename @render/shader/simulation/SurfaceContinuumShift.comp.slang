struct SurfaceCellState {
    float4 depthMomentumTemperature;
    float4 enthalpyAndRates;
    float4 substrateAndMaterial;
};

struct ShiftUniforms {
    int4 shiftColumnsEastPerDomain;
    int4 shiftColumnsNorthPerDomain;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<ShiftUniforms> uniforms : register(b0, space2);
StructuredBuffer<SurfaceCellState> surfaceStatesInput : register(t0, space0);
RWStructuredBuffer<SurfaceCellState> surfaceStatesOutput : register(u0, space1);
#else
ConstantBuffer<ShiftUniforms> uniforms;
StructuredBuffer<SurfaceCellState> surfaceStatesInput;
RWStructuredBuffer<SurfaceCellState> surfaceStatesOutput;
#endif

static const uint kDomainDimension = 512u;
static const uint kCellsPerDomain = 512u * 512u;

[shader("compute")]
[numthreads(8, 8, 1)]
void csMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID) {
    const uint eastIndex = dispatchThreadIdentifier.x;
    const uint northIndex = dispatchThreadIdentifier.y;
    const uint domainIndex = dispatchThreadIdentifier.z;
    if (eastIndex >= kDomainDimension || northIndex >= kDomainDimension || domainIndex >= 4u) {
        return;
    }

    const int shiftEast = uniforms.shiftColumnsEastPerDomain[domainIndex];
    const int shiftNorth = uniforms.shiftColumnsNorthPerDomain[domainIndex];
    const uint sourceEast = uint((int(eastIndex) + shiftEast) & 511);
    const uint sourceNorth = uint((int(northIndex) + shiftNorth) & 511);

    const uint destinationIndex = domainIndex * kCellsPerDomain + northIndex * kDomainDimension + eastIndex;
    const uint sourceIndex = domainIndex * kCellsPerDomain + sourceNorth * kDomainDimension + sourceEast;
    surfaceStatesOutput[destinationIndex] = surfaceStatesInput[sourceIndex];
}
