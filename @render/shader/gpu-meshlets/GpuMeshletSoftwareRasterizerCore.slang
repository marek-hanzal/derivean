// Exact 24.8-subpixel watertight half-space triangle scan-conversion core for SoftwareRasterizeGpuMeshlets.comp.slang
// (Karis, Stubbe & Wihlidal, SIGGRAPH 2021; docs/credits.md). Dispatches strictly by proved overflow-free span bounds:
//   - Micro-triangles (span <= 2895 subpixels, 2*2895^2 + 1 <= 2^24): exact 0-ULP shifted-origin FP32 FMA fast path.
//   - Medium triangles (span <= 32767 subpixels, 2*32767^2 + 1 <= 2^31 - 1, <= 112 px SW meshlets): exact int32.
//   - Clipped / oversized triangles (span > 32767 subpixels): exact int64_t fallback (zero overflow).
#pragma once

#include "gpu-meshlets/GpuMeshletSoftwareRasterCommon.slang"

static const int softwareRasterExactFloatSpanLimitSubpixels = 2895;
static const int softwareRasterExactInt32SpanLimitSubpixels = 32767;

interface IExactSoftwareEdgeFloatConversion { float toSingleFloat(); }
extension int : IExactSoftwareEdgeFloatConversion { float toSingleFloat() { return float(this); } }
extension int64_t : IExactSoftwareEdgeFloatConversion { float toSingleFloat() { return float(this); } }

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

void rasterizeSoftwareTriangleExactFloat(
#ifdef DERIVEAN_DXIL
    RWStructuredBuffer<uint2> softwareVisibilityBuffer,
#else
    RWStructuredBuffer<uint64_t> softwareVisibilityBuffer,
#endif
    int2 shiftedPoint0, int2 shiftedPoint1, int2 shiftedPoint2, float depth0, float depth1, float depth2,
    int minimumPixelX, int maximumPixelX, int minimumPixelY, int maximumPixelY, uint targetWidthPixels,
    uint meshletIndex, uint triangleIndex, uint passPhase
) {
    const float2 point0 = float2(shiftedPoint0);
    const float2 point1 = float2(shiftedPoint1);
    const float2 point2 = float2(shiftedPoint2);
    const float2 edge0Step = float2(point2.y - point1.y, point1.x - point2.x);
    const float2 edge1Step = float2(point0.y - point2.y, point2.x - point0.x);
    const float2 edge2Step = float2(point1.y - point0.y, point0.x - point1.x);

    // Front-facing CCW in screen space (+Y down) matches SDL_GPU_FRONTFACE_COUNTER_CLOCKWISE + CULLMODE_BACK.
    const float doubleArea = fma(edge1Step.y, edge2Step.x, -edge1Step.x * edge2Step.y);
    if (doubleArea <= 0.0) {
        return;
    }

    const float bias0 = (edge0Step.x > 0.0 || (edge0Step.x == 0.0 && edge0Step.y > 0.0)) ? 0.0 : -1.0;
    const float bias1 = (edge1Step.x > 0.0 || (edge1Step.x == 0.0 && edge1Step.y > 0.0)) ? 0.0 : -1.0;
    const float bias2 = (edge2Step.x > 0.0 || (edge2Step.x == 0.0 && edge2Step.y > 0.0)) ? 0.0 : -1.0;
    const float rawEdge0 = fma(-point1.x, edge0Step.x, -point1.y * edge0Step.y);
    const float rawEdge1 = fma(-point2.x, edge1Step.x, -point2.y * edge1Step.y);
    const float rawEdge2 = fma(-point0.x, edge2Step.x, -point0.y * edge2Step.y);
    float rowEdge0 = rawEdge0 + bias0;
    float rowEdge1 = rawEdge1 + bias1;
    float rowEdge2 = rawEdge2 + bias2;

    if (minimumPixelX == maximumPixelX && minimumPixelY == maximumPixelY) {
        if (min(rowEdge0, min(rowEdge1, rowEdge2)) >= 0.0) {
            const float inverseDoubleArea = 1.0 / doubleArea;
            const float depth = fma(rawEdge1, (depth1 - depth0) * inverseDoubleArea,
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

void rasterizeSoftwareTriangleExactInteger<IntegerType : __BuiltinIntegerType & IExactSoftwareEdgeFloatConversion>(
#ifdef DERIVEAN_DXIL
    RWStructuredBuffer<uint2> softwareVisibilityBuffer,
#else
    RWStructuredBuffer<uint64_t> softwareVisibilityBuffer,
#endif
    int2 subpixel0, int2 subpixel1, int2 subpixel2, int2 startSample, float depth0, float depth1, float depth2,
    int minimumPixelX, int maximumPixelX, int minimumPixelY, int maximumPixelY, uint targetWidthPixels,
    uint meshletIndex, uint triangleIndex, uint passPhase
) {
    const IntegerType zeroValue = IntegerType(0);
    const IntegerType negativeOneValue = IntegerType(-1);
    const IntegerType subpixelStepValue = IntegerType(256);
    const IntegerType point0X = IntegerType(subpixel0.x) - IntegerType(startSample.x);
    const IntegerType point0Y = IntegerType(subpixel0.y) - IntegerType(startSample.y);
    const IntegerType point1X = IntegerType(subpixel1.x) - IntegerType(startSample.x);
    const IntegerType point1Y = IntegerType(subpixel1.y) - IntegerType(startSample.y);
    const IntegerType point2X = IntegerType(subpixel2.x) - IntegerType(startSample.x);
    const IntegerType point2Y = IntegerType(subpixel2.y) - IntegerType(startSample.y);
    const IntegerType edge0StepX = point2Y - point1Y;
    const IntegerType edge0StepY = point1X - point2X;
    const IntegerType edge1StepX = point0Y - point2Y;
    const IntegerType edge1StepY = point2X - point0X;
    const IntegerType edge2StepX = point1Y - point0Y;
    const IntegerType edge2StepY = point0X - point1X;
    const IntegerType doubleArea = edge1StepY * edge2StepX - edge1StepX * edge2StepY;
    if (doubleArea <= zeroValue) {
        return;
    }

    const IntegerType bias0 =
        (edge0StepX > zeroValue || (edge0StepX == zeroValue && edge0StepY > zeroValue)) ? zeroValue : negativeOneValue;
    const IntegerType bias1 =
        (edge1StepX > zeroValue || (edge1StepX == zeroValue && edge1StepY > zeroValue)) ? zeroValue : negativeOneValue;
    const IntegerType bias2 =
        (edge2StepX > zeroValue || (edge2StepX == zeroValue && edge2StepY > zeroValue)) ? zeroValue : negativeOneValue;

    IntegerType rowEdge0 = (-point1X * edge0StepX - point1Y * edge0StepY) + bias0;
    IntegerType rowEdge1 = (-point2X * edge1StepX - point2Y * edge1StepY) + bias1;
    IntegerType rowEdge2 = (-point0X * edge2StepX - point0Y * edge2StepY) + bias2;

    const float inverseDoubleArea = 1.0 / doubleArea.toSingleFloat();
    const float scaledDeltaDepth10 = (depth1 - depth0) * inverseDoubleArea;
    const float scaledDeltaDepth20 = (depth2 - depth0) * inverseDoubleArea;
    const IntegerType columnStep0X = edge0StepX * subpixelStepValue;
    const IntegerType columnStep0Y = edge0StepY * subpixelStepValue;
    const IntegerType columnStep1X = edge1StepX * subpixelStepValue;
    const IntegerType columnStep1Y = edge1StepY * subpixelStepValue;
    const IntegerType columnStep2X = edge2StepX * subpixelStepValue;
    const IntegerType columnStep2Y = edge2StepY * subpixelStepValue;

    [loop]
    for (int pixelY = minimumPixelY; pixelY <= maximumPixelY; ++pixelY) {
        IntegerType edge0 = rowEdge0;
        IntegerType edge1 = rowEdge1;
        IntegerType edge2 = rowEdge2;
        const uint rowPixelBase = uint(pixelY) * targetWidthPixels;
        [loop]
        for (int pixelX = minimumPixelX; pixelX <= maximumPixelX; ++pixelX) {
            if ((edge0 | edge1 | edge2) >= zeroValue) {
                const float depth = fma((edge1 - bias1).toSingleFloat(), scaledDeltaDepth10,
                                        fma((edge2 - bias2).toSingleFloat(), scaledDeltaDepth20, depth0));
                if (depth > 0.0 && depth <= 1.0) {
                    writeSoftwareVisibilityPixel(softwareVisibilityBuffer, rowPixelBase + uint(pixelX), asuint(depth),
                                                 meshletIndex, triangleIndex, passPhase);
                }
            }
            edge0 = edge0 + columnStep0X;
            edge1 = edge1 + columnStep1X;
            edge2 = edge2 + columnStep2X;
        }
        rowEdge0 = rowEdge0 + columnStep0Y;
        rowEdge1 = rowEdge1 + columnStep1Y;
        rowEdge2 = rowEdge2 + columnStep2Y;
    }
}

void rasterizeSoftwareTriangle(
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
    const int boundingWidthPixels = maximumPixelX - minimumPixelX;
    const int boundingHeightPixels = maximumPixelY - minimumPixelY;
    const int2 minimumSubpixel = min(subpixel0, min(subpixel1, subpixel2));
    const int2 maximumSubpixel = max(subpixel0, max(subpixel1, subpixel2));

    if (boundingWidthPixels <= 126 && boundingHeightPixels <= 126) {
        const int2 endSpanSubpixels = int2(boundingWidthPixels + 1, boundingHeightPixels + 1) * 256;
        const int2 floatLowerBound = startSample + endSpanSubpixels - softwareRasterExactFloatSpanLimitSubpixels;
        const int2 floatUpperBound = startSample + softwareRasterExactFloatSpanLimitSubpixels;
        if (all(minimumSubpixel >= floatLowerBound) && all(maximumSubpixel <= floatUpperBound) &&
            all((maximumSubpixel - minimumSubpixel) <= softwareRasterExactFloatSpanLimitSubpixels)) {
            rasterizeSoftwareTriangleExactFloat(softwareVisibilityBuffer, subpixel0 - startSample,
                                                subpixel1 - startSample, subpixel2 - startSample, depth0, depth1,
                                                depth2, minimumPixelX, maximumPixelX, minimumPixelY, maximumPixelY,
                                                targetWidthPixels, meshletIndex, triangleIndex, passPhase);
            return;
        }

        const int2 int32LowerBound = startSample + endSpanSubpixels - softwareRasterExactInt32SpanLimitSubpixels;
        const int2 int32UpperBound = startSample + softwareRasterExactInt32SpanLimitSubpixels;
        if (all(minimumSubpixel >= int32LowerBound) && all(maximumSubpixel <= int32UpperBound) &&
            all((maximumSubpixel - minimumSubpixel) <= softwareRasterExactInt32SpanLimitSubpixels)) {
            rasterizeSoftwareTriangleExactInteger<int>(softwareVisibilityBuffer, subpixel0, subpixel1, subpixel2,
                                                       startSample, depth0, depth1, depth2, minimumPixelX,
                                                       maximumPixelX, minimumPixelY, maximumPixelY, targetWidthPixels,
                                                       meshletIndex, triangleIndex, passPhase);
            return;
        }
    }

    rasterizeSoftwareTriangleExactInteger<int64_t>(softwareVisibilityBuffer, subpixel0, subpixel1, subpixel2,
                                                   startSample, depth0, depth1, depth2, minimumPixelX, maximumPixelX,
                                                   minimumPixelY, maximumPixelY, targetWidthPixels, meshletIndex,
                                                   triangleIndex, passPhase);
}
