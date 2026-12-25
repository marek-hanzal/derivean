#pragma once

#include "thermal-globe/ThermalGlobeUniforms.slang"

// SDL_GPU fragment shader resource layout (SDL3 SDL_CreateGPUShader specification):
// - Sampled textures: t0..t2 SpaceSky (EvaluateSpaceSky/CoronalDensity), t3..t4 GlobeTileAtlas in space2.
// - DXIL (D3D12): raw read-only storage buffers at t5..t10 in space2, uniform b0 in space3.
// - Metal: uniform buffer at [[buffer(0)]], followed by storage buffers at [[buffer(1..6)]].
[[vk::binding(3, 2)]] Sampler2DArray globeTileAlbedoAtlas : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler2DArray globeTileElevationThermalAtlas : register(t4, space2) : register(s4, space2);

#ifdef DERIVEAN_DXIL
ConstantBuffer<ThermalGlobeUniforms> uniforms : register(b0, space3);
ByteAddressBuffer globeCellTopology : register(t5, space2);
ByteAddressBuffer globeDelaunayTriangles : register(t6, space2);
ByteAddressBuffer globeHierarchyNodes : register(t7, space2);
ByteAddressBuffer globeCellVisuals : register(t8, space2);
ByteAddressBuffer globeEdgeOverlays : register(t9, space2);
ByteAddressBuffer globeTileQuadtreeNodes : register(t10, space2);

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
    return globeCellVisuals.Load<GlobeCellVisualRecord>(cellIndex * 48u);
}

GlobeEdgeOverlayRecord loadGlobeEdgeOverlay(uint edgeIndex) {
    return globeEdgeOverlays.Load<GlobeEdgeOverlayRecord>(edgeIndex * 16u);
}

GlobeTileNodeRecord loadGlobeTileQuadtreeNode(uint nodeIndex) {
    return globeTileQuadtreeNodes.Load<GlobeTileNodeRecord>(nodeIndex * 32u);
}
#else
ConstantBuffer<ThermalGlobeUniforms> uniforms;
StructuredBuffer<GlobeVoronoiCellRecord> globeCellTopology;
StructuredBuffer<GlobeDelaunayTriangleRecord> globeDelaunayTriangles;
StructuredBuffer<GlobeHierarchyNodeRecord> globeHierarchyNodes;
StructuredBuffer<GlobeCellVisualRecord> globeCellVisuals;
StructuredBuffer<GlobeEdgeOverlayRecord> globeEdgeOverlays;
StructuredBuffer<GlobeTileNodeRecord> globeTileQuadtreeNodes;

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

GlobeTileNodeRecord loadGlobeTileQuadtreeNode(uint nodeIndex) {
    return globeTileQuadtreeNodes[nodeIndex];
}
#endif
