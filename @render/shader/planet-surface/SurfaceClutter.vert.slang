#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceClutterCommon.slang"
#include "planet-surface/SurfaceRoofTopology.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ConstantBuffer<SurfaceClutterBatchUniforms> batchUniforms : register(b1, space1);
ByteAddressBuffer clutterArchetypeVertices : register(t0, space0);
ByteAddressBuffer clutterInstances : register(t1, space0);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<SurfaceClutterBatchUniforms> batchUniforms;
StructuredBuffer<float4> clutterArchetypeVertices;
StructuredBuffer<float4> clutterInstances;
#endif

float4 loadClutterArchetypeVertexWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return clutterArchetypeVertices.Load<float4>(wordIndex * 16u);
#else
    return clutterArchetypeVertices[wordIndex];
#endif
}

float4 loadClutterInstanceWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return clutterInstances.Load<float4>(wordIndex * 16u);
#else
    return clutterInstances[wordIndex];
#endif
}

float3 rotateClutterVectorByQuaternion(float4 unitQuaternion, float3 vectorValue) {
    const float3 imaginary = unitQuaternion.xyz;
    const float3 twiceCross = 2.0 * cross(imaginary, vectorValue);
    return vectorValue + unitQuaternion.w * twiceCross + cross(imaginary, twiceCross);
}

// GPU-instanced geological clutter vertex transform: reconstructs canonical unit quaternion from 32-byte instance
// record, scales and rotates archetype geometry, and curves onto the planetary gnomonic surface identically to terrain.
[shader("vertex")]
SurfaceClutterVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID, uint instanceIdentifier : SV_InstanceID) {
    const uint vertexIndex = batchUniforms.baseVertexOffset + vertexIdentifier;
    const uint instanceIndex = batchUniforms.firstInstanceOffset + instanceIdentifier;

    const uint vertexWordBase = 2u * vertexIndex;
    const float4 localPositionAndBasalContact = loadClutterArchetypeVertexWord(vertexWordBase);
    const float4 localNormalAndReserved = loadClutterArchetypeVertexWord(vertexWordBase + 1u);

    const uint instanceWordBase = 2u * instanceIndex;
    const float4 positionAndScale = loadClutterInstanceWord(instanceWordBase);
    const float4 orientationAndMaterial = loadClutterInstanceWord(instanceWordBase + 1u);

    const float3 orientationImaginary = orientationAndMaterial.xyz;
    const float orientationReal = sqrt(max(1.0 - dot(orientationImaginary, orientationImaginary), 0.0));
    const float4 orientationQuaternion = float4(orientationImaginary, orientationReal);

    const float uniformScaleMeters = positionAndScale.w;
    const float3 scaledLocalPositionMeters = localPositionAndBasalContact.xyz * uniformScaleMeters;
    const float3 rotatedOffsetChartMeters =
        rotateClutterVectorByQuaternion(orientationQuaternion, scaledLocalPositionMeters);
    const float3 rotatedNormalChartUnit =
        normalize(rotateClutterVectorByQuaternion(orientationQuaternion, localNormalAndReserved.xyz));

    const float3 chartPositionMeters = positionAndScale.xyz + rotatedOffsetChartMeters;
    const float2 chartEastSouthMeters = chartPositionMeters.xz;
    const float elevationMeters = chartPositionMeters.y;

    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);
    const float3 projectedPointMeters =
        projectElevatedRoof(chartEastSouthMeters, elevationMeters, planetRadiusMeters);
    const float3 outwardUnit =
        normalize(float3(chartEastSouthMeters.x / planetRadiusMeters, 1.0, chartEastSouthMeters.y / planetRadiusMeters));
    const float3 eastTangentUnit = normalize(float3(1.0, 0.0, 0.0) - outwardUnit * outwardUnit.x);
    const float3 southTangentUnit = cross(eastTangentUnit, outwardUnit);
    const float3 curvedNormalUnit = normalize(
        rotatedNormalChartUnit.x * eastTangentUnit + rotatedNormalChartUnit.y * outwardUnit +
        rotatedNormalChartUnit.z * southTangentUnit);

    const float3 offsetFromEyeMeters = projectedPointMeters - uniforms.eyeMetersAndRadius.xyz;

    SurfaceClutterVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection, float4(offsetFromEyeMeters, 1.0));
    output.surfaceOffsetFromEyeMeters = offsetFromEyeMeters;
    output.planetCenteredPosition = projectedPointMeters / planetRadiusMeters + float3(0.0, 1.0, 0.0);
    output.radialNormal = curvedNormalUnit;
    output.chartAndBasalContact = float4(
        chartEastSouthMeters.x, elevationMeters, chartEastSouthMeters.y, saturate(localPositionAndBasalContact.w));
    output.objectLocalMetersAndScale = float4(scaledLocalPositionMeters, uniformScaleMeters);
    output.localRockNormal = localNormalAndReserved.xyz;
    output.packedMaterialSafeFloat = orientationAndMaterial.w;
    return output;
}
