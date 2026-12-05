#pragma once

#include "camera/type/Camera.hpp"
#include "game/type/Frame.hpp"
#include "gpu/type/GpuContext.hpp"
#include "sky/type/GpuUniforms.hpp"

#include <glm/glm.hpp>

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::render {

// Renders the authoritative concentric distant 3D terrain & ocean LOD mesh seamlessly around local voxel chunks.
class HorizonTerrainRenderer {
public:
    bool init(GpuContext& gpu);
    void reset(SDL_GPUDevice* device);
    void destroy(SDL_GPUDevice* device);

    // Uploads the latest immutable `Frame::horizonMesh` into GPU vertex/index buffers inside the pre-pass copy pass.
    void syncMesh(SDL_GPUDevice* device, SDL_GPUCopyPass* copy, const derivean::Frame& frame);

    // Draws the distant curved terrain & ocean rings into the active HDR + reversed-Z depth render pass.
    bool draw(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass, const GpuContext& gpu,
              const derivean::Frame& frame, const CameraMatrices& cam,
              const SkyUniforms& sky, const ShadowFragUniforms& shadowUniforms,
              float elapsedSec) const;

    [[nodiscard]] bool hasMesh() const noexcept { return vertexBuf_ != nullptr && indexBuf_ != nullptr && indexCount_ > 0; }
    [[nodiscard]] uint32_t triangleCount() const noexcept { return indexCount_ / 3u; }

private:
    struct VertexGpu {
        glm::vec4 posFade{};     // xyz = curved local pos relative to mesh origin, w = distanceFade
        glm::vec4 normalRough{}; // xyz = smooth unit normal, w = roughness
        glm::vec4 colorFlags{};  // rgb = linear RGB albedo, w = float(flags)
    };
    static_assert(sizeof(VertexGpu) == 48);

    SDL_GPUGraphicsPipeline* pipeline_{};
    SDL_GPUBuffer* vertexBuf_{};
    SDL_GPUBuffer* indexBuf_{};
    SDL_GPUTransferBuffer* staging_{};
    uint32_t vertexBufCap_{};
    uint32_t indexBufCap_{};
    uint32_t stagingCap_{};
    uint32_t indexCount_{};
    uint64_t uploadedRevision_{};

    std::array<double, 3> meshOrigin_{0.0, 0.0, 0.0};
    double innerHalfExtentM_{112.0};
    double outerHalfExtentM_{114688.0};
    double planetRadiusM_{6371000.0};
    double seaLevelM_{0.0};
    std::vector<VertexGpu> cpuScratch_;
};

} // namespace derivean::render
