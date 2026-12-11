#pragma once

#include "thermal-globe/ThermalGlobeUniforms.slang"

// SDL_GPU fragment shader resource layout (SDL3 SDL_CreateGPUShader specification):
// - DXIL (D3D12): sampled textures t0..t2 in space2, raw read-only storage buffers
//   (R32_TYPELESS / D3D12_BUFFER_SRV_FLAG_RAW -> ByteAddressBuffer) at t3..t6 in space2,
//   uniform buffer b0 in space3.
// - Metal: uniform buffer at [[buffer(0)]], followed by storage buffers at [[buffer(1..4)]].
#ifdef DERIVEAN_DXIL
ConstantBuffer<ThermalGlobeUniforms> uniforms : register(b0, space3);
ByteAddressBuffer globeCellTopology : register(t3, space2);
ByteAddressBuffer globeDelaunayTriangles : register(t4, space2);
ByteAddressBuffer globeHierarchyNodes : register(t5, space2);
ByteAddressBuffer globeCellVisuals : register(t6, space2);

GlobeVoronoiCellRecord loadGlobeCellTopology(uint cellIndex) {
    return globeCellTopology.Load<GlobeVoronoiCellRecord>(cellIndex * 48u);
}

GlobeDelaunayTriangleRecord loadGlobeDelaunayTriangle(uint triangleIndex) {
    return globeDelaunayTriangles.Load<GlobeDelaunayTriangleRecord>(triangleIndex * 32u);
}

GlobeHierarchyNodeRecord loadGlobeHierarchyNode(uint nodeIndex) {
    return globeHierarchyNodes.Load<GlobeHierarchyNodeRecord>(nodeIndex * 32u);
}

float4 loadGlobeCellVisual(uint cellIndex) {
    return globeCellVisuals.Load<float4>(cellIndex * 16u);
}

#else
ConstantBuffer<ThermalGlobeUniforms> uniforms;
StructuredBuffer<GlobeVoronoiCellRecord> globeCellTopology;
StructuredBuffer<GlobeDelaunayTriangleRecord> globeDelaunayTriangles;
StructuredBuffer<GlobeHierarchyNodeRecord> globeHierarchyNodes;
StructuredBuffer<float4> globeCellVisuals;

GlobeVoronoiCellRecord loadGlobeCellTopology(uint cellIndex) {
    return globeCellTopology[cellIndex];
}

GlobeDelaunayTriangleRecord loadGlobeDelaunayTriangle(uint triangleIndex) {
    return globeDelaunayTriangles[triangleIndex];
}

GlobeHierarchyNodeRecord loadGlobeHierarchyNode(uint nodeIndex) {
    return globeHierarchyNodes[nodeIndex];
}

float4 loadGlobeCellVisual(uint cellIndex) {
    return globeCellVisuals[cellIndex];
}

#endif
