// Conservative reversed-Z min() downsample across Hi-Z pyramid mips 2..M-1 using separate ping/pong scratch textures
// (zero same-texture read/write aliasing on Metal, DX12, and Vulkan) with exact odd-dimension extra edge coverage.
#include "visibility-buffer/HiZPyramidBuildCommon.slang"

#ifdef DERIVEAN_DXIL
Texture2D<float> sourceScratchTexture : register(t0, space0);
WTexture2D<float> destinationPyramidMipOutput : register(u0, space1);
WTexture2D<float> destinationScratchOutput : register(u1, space1);
ConstantBuffer<HierarchicalDepthBuildUniforms> buildUniforms : register(b0, space2);
#else
ConstantBuffer<HierarchicalDepthBuildUniforms> buildUniforms;
Texture2D<float> sourceScratchTexture;
WTexture2D<float> destinationPyramidMipOutput;
WTexture2D<float> destinationScratchOutput;
#endif

float loadSourceScratchDepth(uint sourceX, uint sourceY, uint sourceWidth, uint sourceHeight) {
    const uint clampedX = min(sourceX, sourceWidth - 1u);
    const uint clampedY = min(sourceY, sourceHeight - 1u);
    return sourceScratchTexture.Load(int3(int(clampedX), int(clampedY), 0)).r;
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
        min(loadSourceScratchDepth(baseX, baseY, sourceWidth, sourceHeight),
            loadSourceScratchDepth(baseX + 1u, baseY, sourceWidth, sourceHeight)),
        min(loadSourceScratchDepth(baseX, baseY + 1u, sourceWidth, sourceHeight),
            loadSourceScratchDepth(baseX + 1u, baseY + 1u, sourceWidth, sourceHeight)));

    if (footprint.extraColumn) {
        minimumDepth = min(minimumDepth, loadSourceScratchDepth(baseX + 2u, baseY, sourceWidth, sourceHeight));
        minimumDepth = min(minimumDepth, loadSourceScratchDepth(baseX + 2u, baseY + 1u, sourceWidth, sourceHeight));
    }
    if (footprint.extraRow) {
        minimumDepth = min(minimumDepth, loadSourceScratchDepth(baseX, baseY + 2u, sourceWidth, sourceHeight));
        minimumDepth = min(minimumDepth, loadSourceScratchDepth(baseX + 1u, baseY + 2u, sourceWidth, sourceHeight));
    }
    if (footprint.extraColumn && footprint.extraRow) {
        minimumDepth = min(minimumDepth, loadSourceScratchDepth(baseX + 2u, baseY + 2u, sourceWidth, sourceHeight));
    }

    destinationPyramidMipOutput.Store(threadIdentifier.xy, minimumDepth);
    if (buildUniforms.buildOptionsAndReserved.x != 0u) {
        destinationScratchOutput.Store(threadIdentifier.xy, minimumDepth);
    }
}
