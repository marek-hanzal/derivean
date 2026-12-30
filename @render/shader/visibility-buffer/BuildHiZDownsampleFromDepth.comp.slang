// Conservative reversed-Z min() downsample from visibilityDepthBuffer (mip 0) into Hi-Z pyramid mip 1 and ping scratch
// texture, including odd-dimension extra edge texels so no occludee can ever be falsely culled (0.0 = far, 1.0 = near).
#include "visibility-buffer/HiZPyramidBuildCommon.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer visibilityDepthBuffer : register(t0, space0);
WTexture2D<float> hiZMipOutput : register(u0, space1);
WTexture2D<float> hiZScratchOutput : register(u1, space1);
ConstantBuffer<HierarchicalDepthBuildUniforms> buildUniforms : register(b0, space2);
#else
ConstantBuffer<HierarchicalDepthBuildUniforms> buildUniforms;
StructuredBuffer<uint> visibilityDepthBuffer;
WTexture2D<float> hiZMipOutput;
WTexture2D<float> hiZScratchOutput;
#endif

float loadVisibilityDepthScalar(uint sourceX, uint sourceY, uint sourceWidth, uint sourceHeight) {
    const uint clampedX = min(sourceX, sourceWidth - 1u);
    const uint clampedY = min(sourceY, sourceHeight - 1u);
    const uint linearIndex = clampedY * sourceWidth + clampedX;
#ifdef DERIVEAN_DXIL
    const uint depthBits = visibilityDepthBuffer.Load(linearIndex * 4u);
#else
    const uint depthBits = visibilityDepthBuffer[linearIndex];
#endif
    return depthBits != 0u ? max(asfloat(depthBits), 0.0) : 0.0;
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    HiZDownsampleFootprint footprint;
    if (!resolveHiZDownsampleFootprint(threadIdentifier, buildUniforms, footprint)) {
        return;
    }

    const uint baseX = footprint.baseX;
    const uint baseY = footprint.baseY;
    const uint sourceWidth = footprint.sourceWidth;
    const uint sourceHeight = footprint.sourceHeight;
    float minimumDepth = min(
        min(loadVisibilityDepthScalar(baseX, baseY, sourceWidth, sourceHeight),
            loadVisibilityDepthScalar(baseX + 1u, baseY, sourceWidth, sourceHeight)),
        min(loadVisibilityDepthScalar(baseX, baseY + 1u, sourceWidth, sourceHeight),
            loadVisibilityDepthScalar(baseX + 1u, baseY + 1u, sourceWidth, sourceHeight)));

    if (footprint.extraColumn) {
        minimumDepth = min(minimumDepth, loadVisibilityDepthScalar(baseX + 2u, baseY, sourceWidth, sourceHeight));
        minimumDepth = min(minimumDepth, loadVisibilityDepthScalar(baseX + 2u, baseY + 1u, sourceWidth, sourceHeight));
    }
    if (footprint.extraRow) {
        minimumDepth = min(minimumDepth, loadVisibilityDepthScalar(baseX, baseY + 2u, sourceWidth, sourceHeight));
        minimumDepth = min(minimumDepth, loadVisibilityDepthScalar(baseX + 1u, baseY + 2u, sourceWidth, sourceHeight));
    }
    if (footprint.extraColumn && footprint.extraRow) {
        minimumDepth = min(minimumDepth, loadVisibilityDepthScalar(baseX + 2u, baseY + 2u, sourceWidth, sourceHeight));
    }

    hiZMipOutput.Store(threadIdentifier.xy, minimumDepth);
    if (buildUniforms.buildOptionsAndReserved.x != 0u) {
        hiZScratchOutput.Store(threadIdentifier.xy, minimumDepth);
    }
}
