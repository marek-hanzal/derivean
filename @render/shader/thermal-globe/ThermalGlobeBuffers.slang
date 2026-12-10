#pragma once

#include "thermal-globe/ThermalGlobeUniforms.slang"

// SDL_GPU fragment shader resource layout (SDL3 SDL_CreateGPUShader specification):
// - DXIL (D3D12): sampled textures t0..t2 in space2, raw read-only storage buffers
//   (R32_TYPELESS / D3D12_BUFFER_SRV_FLAG_RAW -> ByteAddressBuffer) at t3..t7 in space2,
//   uniform buffer b0 in space3.
// - Metal: uniform buffer at [[buffer(0)]], followed by storage buffers at [[buffer(1..5)]].
#ifdef DERIVEAN_DXIL
ConstantBuffer<ThermalGlobeUniforms> uniforms : register(b0, space3);
ByteAddressBuffer globeCellTopology : register(t3, space2);
ByteAddressBuffer globeDelaunayTriangles : register(t4, space2);
ByteAddressBuffer globeHierarchyNodes : register(t5, space2);
ByteAddressBuffer globeCellVisuals : register(t6, space2);
ByteAddressBuffer globeEdgeOverlays : register(t7, space2);

GlobeVoronoiCellRecord loadGlobeCellTopology(uint cellIndex) {
    return globeCellTopology.Load<GlobeVoronoiCellRecord>(cellIndex * 80u);
}

GlobeDelaunayTriangleRecord loadGlobeDelaunayTriangle(uint triangleIndex) {
    return globeDelaunayTriangles.Load<GlobeDelaunayTriangleRecord>(triangleIndex * 32u);
}

GlobeHierarchyNodeRecord loadGlobeHierarchyNode(uint nodeIndex) {
    return globeHierarchyNodes.Load<GlobeHierarchyNodeRecord>(nodeIndex * 32u);
}

GlobeCellVisualRecord loadGlobeCellVisual(uint cellIndex) {
    return globeCellVisuals.Load<GlobeCellVisualRecord>(cellIndex * 32u);
}

GlobeEdgeOverlayRecord loadGlobeEdgeOverlay(uint edgeIndex) {
    return globeEdgeOverlays.Load<GlobeEdgeOverlayRecord>(edgeIndex * 16u);
}
#else
ConstantBuffer<ThermalGlobeUniforms> uniforms;
StructuredBuffer<GlobeVoronoiCellRecord> globeCellTopology;
StructuredBuffer<GlobeDelaunayTriangleRecord> globeDelaunayTriangles;
StructuredBuffer<GlobeHierarchyNodeRecord> globeHierarchyNodes;
StructuredBuffer<GlobeCellVisualRecord> globeCellVisuals;
StructuredBuffer<GlobeEdgeOverlayRecord> globeEdgeOverlays;

GlobeVoronoiCellRecord loadGlobeCellTopology(uint cellIndex) {
    return globeCellTopology[cellIndex];
}

GlobeDelaunayTriangleRecord loadGlobeDelaunayTriangle(uint triangleIndex) {
    return globeDelaunayTriangles[triangleIndex];
}

GlobeHierarchyNodeRecord loadGlobeHierarchyNode(uint nodeIndex) {
    return globeHierarchyNodes[nodeIndex];
}

GlobeCellVisualRecord loadGlobeCellVisual(uint cellIndex) {
    return globeCellVisuals[cellIndex];
}

GlobeEdgeOverlayRecord loadGlobeEdgeOverlay(uint edgeIndex) {
    return globeEdgeOverlays[edgeIndex];
}
#endif
