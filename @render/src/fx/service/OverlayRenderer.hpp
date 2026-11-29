#pragma once

#include "camera/type/Camera.hpp"
#include "game/type/Frame.hpp"
#include "gpu/type/GpuContext.hpp"
#include "sky/type/GpuUniforms.hpp"

#include <glm/glm.hpp>

#include <cstdint>
#include <unordered_map>
#include <vector>

namespace derivean::render {

// Renders aimed voxel brush highlight (`frame.target`), dynamic Jolt falling debris (`spawned`/`debris`/`retired`),
// and voxel sand/water/foam particles (`frame.particles`) cleanly inside the main HDR+Depth pass.
class OverlayRenderer {
public:
    bool init(GpuContext& gpu);
    void resetWorld();
    void destroy(SDL_GPUDevice* device);

    // Ingests debris/particle/target geometry and uploads dynamic vertex buffer during the frame copy pass.
    void prepareFrame(const derivean::Frame& frame, const CameraMatrices& cam,
                      SDL_GPUDevice* device, SDL_GPUCopyPass* copyPass,
                      std::vector<SDL_GPUTransferBuffer*>& frameStaging);

    void draw(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass,
              const CameraMatrices& cam, const SkyUniforms& sky);

private:
    struct DebrisQuad {
        glm::vec3 localVerts[4]{};
        glm::vec3 normal{};
        glm::vec3 color{};
    };

    struct DebrisPiece {
        std::vector<DebrisQuad> quads;
        derivean::Pose pose{};
        bool hasPose{};
    };

    SDL_GPUGraphicsPipeline* solidPipeline_{};
    SDL_GPUGraphicsPipeline* blendPipeline_{};
    SDL_GPUBuffer* vbuf_{};
    uint32_t vbufCapacityBytes_{};
    uint32_t solidVertCount_{};
    uint32_t blendVertOffset_{};
    uint32_t blendVertCount_{};

    std::unordered_map<uint32_t, DebrisPiece> debris_;
};

} // namespace derivean::render
