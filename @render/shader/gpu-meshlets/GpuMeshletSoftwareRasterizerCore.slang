// Shifted-origin 24.8-subpixel FP32 FMA half-space triangle scan-conversion core for
// SoftwareRasterizeGpuMeshlets.comp.slang (Karis, Stubbe & Wihlidal, SIGGRAPH 2021; docs/credits.md).
// Shifting vertices by startSample = (minPixelX*256 + 128, minPixelY*256 + 128) keeps all edge products exact 0-ULP
// integers in IEEE-754 FP32 for micro-triangles <= 16 px while running at full-rate Apple Silicon FP32 FMA with
// single-cycle fmin3 inside test, single-pixel fast path, and deferred depth evaluation strictly on pixel hits.
#pragma once

#include "gpu-meshlets/GpuMeshletSoftwareRasterCommon.slang"

#ifndef DERIVEAN_DXIL
__target_intrinsic(metal, "atomic_max_explicit((device atomic_ulong*)($0), $1, memory_order_relaxed)")
void metalAtomicMaxUnsignedLong(inout uint64_t destination, uint64_t value);

void writeSoftwareVisibilityPixel(RWStructuredBuffer<uint64_t> softwareVisibilityBuffer, uint pixelLinearIndex,
                                  uint depthBits, uint meshletIndex, uint triangleIndex, uint /*passPhase*/) {
    const uint64_t packedEntry = packSoftwareVisibilityEntry64(depthBits, meshletIndex, triangleIndex);
    __target_switch {
    case metal:
        metalAtomicMaxUnsignedLong(softwareVisibilityBuffer[pixelLinearIndex], packedEntry);
        break;
    default:
        InterlockedMax(softwareVisibilityBuffer[pixelLinearIndex], packedEntry);
        break;
    }
}
#else
void writeSoftwareVisibilityPixel(RWStructuredBuffer<uint2> softwareVisibilityBuffer, uint pixelLinearIndex,
                                  uint depthBits, uint meshletIndex, uint triangleIndex, uint passPhase) {
    if (passPhase == 0u) {
        uint previousDepthBits = 0u;
        InterlockedMax(softwareVisibilityBuffer[pixelLinearIndex].y, depthBits, previousDepthBits);
    } else if (softwareVisibilityBuffer[pixelLinearIndex].y == depthBits) {
        uint previousPayload = 0u;
        InterlockedMax(softwareVisibilityBuffer[pixelLinearIndex].x,
                       packSoftwareVisibilityPayload(meshletIndex, triangleIndex), previousPayload);
    }
}
#endif

void rasterizeSoftwareTriangleShiftedFloat(
#ifdef DERIVEAN_DXIL
    RWStructuredBuffer<uint2> softwareVisibilityBuffer,
#else
    RWStructuredBuffer<uint64_t> softwareVisibilityBuffer,
#endif
    int2 subpixel0, int2 subpixel1, int2 subpixel2, float depth0, float depth1, float depth2, int minimumPixelX,
    int maximumPixelX, int minimumPixelY, int maximumPixelY, uint targetWidthPixels, uint meshletIndex,
    uint triangleIndex, uint passPhase
) {
    const int2 startSample = int2(minimumPixelX * 256 + 128, minimumPixelY * 256 + 128);
    const float2 point0 = float2(subpixel0 - startSample);
    const float2 point1 = float2(subpixel1 - startSample);
    const float2 point2 = float2(subpixel2 - startSample);

    const float2 edge0Step = float2(point2.y - point1.y, point1.x - point2.x);
    const float2 edge1Step = float2(point0.y - point2.y, point2.x - point0.x);
    const float2 edge2Step = float2(point1.y - point0.y, point0.x - point1.x);

    // Front-facing CCW in screen space (+Y down) matches SDL_GPU_FRONTFACE_COUNTER_CLOCKWISE + CULLMODE_BACK.
    const float doubleArea = fma(edge1Step.y, edge2Step.x, -edge1Step.x * edge2Step.y);
    if (doubleArea <= 0.0) {
        return;
    }

    // Exact top-left fill bias (-1.0 subpixel^2 on non-top-left edges -> exact integer test via single-cycle fmin3).
    const float bias0 = (edge0Step.x > 0.0 || (edge0Step.x == 0.0 && edge0Step.y > 0.0)) ? 0.0 : -1.0;
    const float bias1 = (edge1Step.x > 0.0 || (edge1Step.x == 0.0 && edge1Step.y > 0.0)) ? 0.0 : -1.0;
    const float bias2 = (edge2Step.x > 0.0 || (edge2Step.x == 0.0 && edge2Step.y > 0.0)) ? 0.0 : -1.0;

    const float rawEdge0 = fma(-point1.x, edge0Step.x, -point1.y * edge0Step.y);
    const float rawEdge1 = fma(-point2.x, edge1Step.x, -point2.y * edge1Step.y);
    const float rawEdge2 = fma(-point0.x, edge2Step.x, -point0.y * edge2Step.y);
    float rowEdge0 = rawEdge0 + bias0;
    float rowEdge1 = rawEdge1 + bias1;
    float rowEdge2 = rawEdge2 + bias2;

    // Single-pixel micro-triangle fast path (Karis SIGGRAPH 2021): skip reciprocal, increments, and loops completely.
    if (minimumPixelX == maximumPixelX && minimumPixelY == maximumPixelY) {
        if (min(rowEdge0, min(rowEdge1, rowEdge2)) >= 0.0) {
            const float inverseDoubleArea = 1.0 / doubleArea;
            const float depth =
                fma(rawEdge1, (depth1 - depth0) * inverseDoubleArea,
                    fma(rawEdge2, (depth2 - depth0) * inverseDoubleArea, depth0));
            if (depth > 0.0 && depth <= 1.0) {
                writeSoftwareVisibilityPixel(softwareVisibilityBuffer,
                                             uint(minimumPixelY) * targetWidthPixels + uint(minimumPixelX),
                                             asuint(depth), meshletIndex, triangleIndex, passPhase);
            }
        }
        return;
    }

    const float inverseDoubleArea = 1.0 / doubleArea;
    const float scaledDeltaDepth10 = (depth1 - depth0) * inverseDoubleArea;
    const float scaledDeltaDepth20 = (depth2 - depth0) * inverseDoubleArea;
    const float2 columnStep0 = edge0Step * 256.0;
    const float2 columnStep1 = edge1Step * 256.0;
    const float2 columnStep2 = edge2Step * 256.0;

    [loop]
    for (int pixelY = minimumPixelY; pixelY <= maximumPixelY; ++pixelY) {
        float edge0 = rowEdge0;
        float edge1 = rowEdge1;
        float edge2 = rowEdge2;
        const uint rowPixelBase = uint(pixelY) * targetWidthPixels;

        [loop]
        for (int pixelX = minimumPixelX; pixelX <= maximumPixelX; ++pixelX) {
            if (min(edge0, min(edge1, edge2)) >= 0.0) {
                // Deferred depth evaluation strictly on pixel hits frees 4 loop registers & eliminates scanline drift.
                const float depth =
                    fma(edge1 - bias1, scaledDeltaDepth10, fma(edge2 - bias2, scaledDeltaDepth20, depth0));
                if (depth > 0.0 && depth <= 1.0) {
                    writeSoftwareVisibilityPixel(softwareVisibilityBuffer, rowPixelBase + uint(pixelX), asuint(depth),
                                                 meshletIndex, triangleIndex, passPhase);
                }
            }
            edge0 += columnStep0.x;
            edge1 += columnStep1.x;
            edge2 += columnStep2.x;
        }

        rowEdge0 += columnStep0.y;
        rowEdge1 += columnStep1.y;
        rowEdge2 += columnStep2.y;
    }
}
