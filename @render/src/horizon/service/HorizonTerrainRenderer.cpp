// Cohesive authoritative concentric distant 3D terrain & ocean LOD renderer: SDL_GPU pipeline lifecycle,
// cycling vertex/index buffer sync, settled inner cutout clip-box, and reversed-Z draw pass (274 lines).
#include "horizon/service/HorizonTerrainRenderer.hpp"

#include <algorithm>
#include <cstdio>
#include <cstring>

namespace derivean::render {
namespace {

inline uint32_t align16(uint32_t v) noexcept {
    return (v + 15u) & ~15u;
}

bool ensureBuffer(SDL_GPUDevice* device, SDL_GPUBufferUsageFlags usage,
                  SDL_GPUBuffer*& buf, uint32_t& cap, uint32_t needed) {
    if (needed == 0) return true;
    if (buf && cap >= needed) return true;
    if (buf) {
        SDL_ReleaseGPUBuffer(device, buf);
        buf = nullptr;
        cap = 0;
    }
    SDL_GPUBufferCreateInfo binfo{};
    binfo.usage = usage;
    binfo.size = needed;
    buf = SDL_CreateGPUBuffer(device, &binfo);
    if (!buf) return false;
    cap = needed;
    return true;
}

struct alignas(16) HorizonUniforms {
    glm::mat4 viewProj{1.0f};
    glm::vec4 meshOffsetAndRadius{}; // xyz = meshOrigin - cam.renderOrigin, w = planetRadius m
    glm::vec4 eyeAndTime{};          // xyz = cam.eyeRender, w = elapsedSec
    glm::vec4 clipBox{};             // xy = settled inner clip minXZ, zw = settled inner clip maxXZ
    glm::vec4 cloudPlace0{};
    glm::vec4 cloudPlace1{};
    glm::vec4 cloudBeyond{};
    glm::vec4 params{};              // x = innerHalfExtentM, y = outerHalfExtentM, z = seaLevelRenderY, w = unused
};
static_assert(sizeof(HorizonUniforms) == 11 * 16);

// Computes the outermost contiguous settled box owned by TerrainRenderer (voxels + settled FarCubes) so
// HorizonTerrain seamlessly fills everything outside it without z-fighting or interfering with WaterSheet bedDepth.
glm::vec4 computeSettledClipBox(const derivean::Frame& frame, const CameraMatrices& cam) {
    struct Box2 {
        double minX{1e9}, maxX{-1e9}, minZ{1e9}, maxZ{-1e9};
        bool valid() const noexcept { return minX < maxX && minZ < maxZ; }
    };
    const auto holds = [](const Box2& outer, const Box2& inner) noexcept {
        return outer.minX <= inner.minX && outer.minZ <= inner.minZ &&
               outer.maxX >= inner.maxX && outer.maxZ >= inner.maxZ;
    };

    Box2 settled{};
    if (frame.voxelBox) {
        Box2 b{frame.voxelBox->min[0], frame.voxelBox->max[0], frame.voxelBox->min[2], frame.voxelBox->max[2]};
        if (b.valid()) settled = b;
    }
    for (const auto& lv : frame.cubeLevels) {
        if (lv.level < 1 || !lv.box) continue;
        Box2 b{lv.box->min[0], lv.box->max[0], lv.box->min[2], lv.box->max[2]};
        if (!b.valid()) continue;
        if (!settled.valid() || holds(b, settled)) {
            settled = b;
        }
    }
    if (!settled.valid()) {
        return glm::vec4(1.0f, 1.0f, -1.0f, -1.0f); // inactive clip box
    }
    // Inset slightly so a narrow overlap band seals any seam while reversed-Z depth bias lets settled cubes win.
    const double span = std::min(settled.maxX - settled.minX, settled.maxZ - settled.minZ);
    const double inset = std::min(2.0, span * 0.05);
    return glm::vec4(
        float(settled.minX + inset - cam.renderOrigin[0]),
        float(settled.minZ + inset - cam.renderOrigin[2]),
        float(settled.maxX - inset - cam.renderOrigin[0]),
        float(settled.maxZ - inset - cam.renderOrigin[2]));
}

} // namespace

bool HorizonTerrainRenderer::init(GpuContext& gpu) {
    SDL_GPUDevice* dev = gpu.device();
    SDL_GPUShader* vs = loadEmbeddedShader(dev, {"shader/terrain/HorizonTerrain.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 1});
    SDL_GPUShader* fs = loadEmbeddedShader(dev, {"shader/terrain/HorizonTerrain.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 2, 0, 0, 2});
    if (!vs || !fs) {
        if (vs) SDL_ReleaseGPUShader(dev, vs);
        if (fs) SDL_ReleaseGPUShader(dev, fs);
        return false;
    }

    SDL_GPUVertexBufferDescription vbufDesc{};
    vbufDesc.slot = 0;
    vbufDesc.pitch = sizeof(VertexGpu);
    vbufDesc.input_rate = SDL_GPU_VERTEXINPUTRATE_VERTEX;

    SDL_GPUVertexAttribute vattrs[3]{};
    for (uint32_t i = 0; i < 3; ++i) {
        vattrs[i].location = i;
        vattrs[i].buffer_slot = 0;
        vattrs[i].format = SDL_GPU_VERTEXELEMENTFORMAT_FLOAT4;
        vattrs[i].offset = i * uint32_t(sizeof(glm::vec4));
    }

    SDL_GPUColorTargetDescription hdrTarget{};
    hdrTarget.format = gpu.hdrFormat();

    SDL_GPUGraphicsPipelineCreateInfo pi{};
    pi.vertex_shader = vs;
    pi.fragment_shader = fs;
    pi.vertex_input_state.vertex_buffer_descriptions = &vbufDesc;
    pi.vertex_input_state.num_vertex_buffers = 1;
    pi.vertex_input_state.vertex_attributes = vattrs;
    pi.vertex_input_state.num_vertex_attributes = 3;
    pi.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    pi.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    pi.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_BACK;
    pi.rasterizer_state.front_face = SDL_GPU_FRONTFACE_COUNTER_CLOCKWISE;
    // Slight negative depth bias in reversed-Z pushes distant LOD microscopically behind local voxel/cube seams.
    pi.rasterizer_state.enable_depth_bias = true;
    pi.rasterizer_state.depth_bias_constant_factor = -2.0f;
    pi.rasterizer_state.depth_bias_slope_factor = -2.0f;
    pi.depth_stencil_state.enable_depth_test = true;
    pi.depth_stencil_state.enable_depth_write = true;
    pi.depth_stencil_state.compare_op = SDL_GPU_COMPAREOP_GREATER;
    pi.target_info.color_target_descriptions = &hdrTarget;
    pi.target_info.num_color_targets = 1;
    pi.target_info.depth_stencil_format = gpu.depthFormat();
    pi.target_info.has_depth_stencil_target = true;

    pipeline_ = SDL_CreateGPUGraphicsPipeline(dev, &pi);
    SDL_ReleaseGPUShader(dev, vs);
    SDL_ReleaseGPUShader(dev, fs);
    if (!pipeline_) {
        std::fprintf(stderr, "[horizon] Failed to create HorizonTerrain pipeline: %s\n", SDL_GetError());
        return false;
    }
    return true;
}

void HorizonTerrainRenderer::reset(SDL_GPUDevice* device) {
    indexCount_ = 0;
    uploadedRevision_ = 0;
    meshOrigin_ = {0.0, 0.0, 0.0};
    cpuScratch_.clear();
    if (device) {
        if (vertexBuf_) { SDL_ReleaseGPUBuffer(device, vertexBuf_); vertexBuf_ = nullptr; }
        if (indexBuf_) { SDL_ReleaseGPUBuffer(device, indexBuf_); indexBuf_ = nullptr; }
        if (staging_) { SDL_ReleaseGPUTransferBuffer(device, staging_); staging_ = nullptr; }
    }
    vertexBufCap_ = 0;
    indexBufCap_ = 0;
    stagingCap_ = 0;
}

void HorizonTerrainRenderer::destroy(SDL_GPUDevice* device) {
    if (!device) return;
    if (pipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, pipeline_); pipeline_ = nullptr; }
    reset(device);
}

void HorizonTerrainRenderer::syncMesh(SDL_GPUDevice* device, SDL_GPUCopyPass* copy, const derivean::Frame& frame) {
    if (!device || !copy) return;
    if (frame.sphere.recentered) {
        indexCount_ = 0;
        uploadedRevision_ = 0;
    }
    if (!frame.horizonMesh || frame.horizonMesh->empty()) {
        indexCount_ = 0;
        return;
    }
    if (frame.horizonMeshRevision == uploadedRevision_ && indexCount_ > 0) {
        return;
    }

    const auto& mesh = *frame.horizonMesh;
    const size_t nVerts = mesh.vertices.size();
    const size_t nIdx = mesh.indices.size();
    cpuScratch_.resize(nVerts);
    for (size_t i = 0; i < nVerts; ++i) {
        const auto& v = mesh.vertices[i];
        cpuScratch_[i] = {
            glm::vec4(v.pos[0], v.pos[1], v.pos[2], v.distanceFade),
            glm::vec4(v.normal[0], v.normal[1], v.normal[2], v.roughness),
            glm::vec4(v.color[0], v.color[1], v.color[2], float(v.flags)),
        };
    }

    const uint32_t vbBytes = uint32_t(nVerts * sizeof(VertexGpu));
    const uint32_t ibBytes = uint32_t(nIdx * sizeof(uint32_t));
    if (!ensureBuffer(device, SDL_GPU_BUFFERUSAGE_VERTEX, vertexBuf_, vertexBufCap_, vbBytes)) return;
    if (!ensureBuffer(device, SDL_GPU_BUFFERUSAGE_INDEX, indexBuf_, indexBufCap_, ibBytes)) return;

    const uint32_t ibOff = align16(vbBytes);
    const uint32_t totalBytes = align16(ibOff + ibBytes);
    if (!staging_ || stagingCap_ < totalBytes) {
        if (staging_) SDL_ReleaseGPUTransferBuffer(device, staging_);
        SDL_GPUTransferBufferCreateInfo tbinfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, totalBytes, 0};
        staging_ = SDL_CreateGPUTransferBuffer(device, &tbinfo);
        stagingCap_ = staging_ ? totalBytes : 0u;
        if (!staging_) return;
    }

    auto* dst = static_cast<uint8_t*>(SDL_MapGPUTransferBuffer(device, staging_, true));
    if (!dst) return;
    std::memcpy(dst, cpuScratch_.data(), vbBytes);
    std::memcpy(dst + ibOff, mesh.indices.data(), ibBytes);
    SDL_UnmapGPUTransferBuffer(device, staging_);

    SDL_GPUTransferBufferLocation vbSrc{staging_, 0};
    SDL_GPUBufferRegion vbDst{vertexBuf_, 0, vbBytes};
    SDL_UploadToGPUBuffer(copy, &vbSrc, &vbDst, true);

    SDL_GPUTransferBufferLocation ibSrc{staging_, ibOff};
    SDL_GPUBufferRegion ibDst{indexBuf_, 0, ibBytes};
    SDL_UploadToGPUBuffer(copy, &ibSrc, &ibDst, true);

    indexCount_ = uint32_t(nIdx);
    uploadedRevision_ = frame.horizonMeshRevision;
    meshOrigin_ = mesh.origin;
    innerHalfExtentM_ = mesh.innerHalfExtentM;
    outerHalfExtentM_ = mesh.outerHalfExtentM;
    planetRadiusM_ = mesh.planetRadiusM;
    seaLevelM_ = mesh.seaLevelM;
}

bool HorizonTerrainRenderer::draw(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass, const GpuContext& gpu,
                                  const derivean::Frame& frame, const CameraMatrices& cam,
                                  const SkyUniforms& sky, const ShadowFragUniforms& shadowUniforms,
                                  float elapsedSec) const {
    if (!pipeline_ || !hasMesh()) return false;

    HorizonUniforms u{};
    u.viewProj = cam.viewProj;
    u.meshOffsetAndRadius = glm::vec4(
        float(meshOrigin_[0] - cam.renderOrigin[0]),
        float(meshOrigin_[1] - cam.renderOrigin[1]),
        float(meshOrigin_[2] - cam.renderOrigin[2]),
        float(planetRadiusM_));
    u.eyeAndTime = glm::vec4(cam.eyeRender, elapsedSec);
    u.clipBox = computeSettledClipBox(frame, cam);
    u.cloudPlace0 = shadowUniforms.cloudPlace0;
    u.cloudPlace1 = shadowUniforms.cloudPlace1;
    u.cloudBeyond = shadowUniforms.cloudBeyond;
    u.params = glm::vec4(
        float(innerHalfExtentM_),
        float(outerHalfExtentM_),
        float(seaLevelM_ - cam.renderOrigin[1]),
        0.0f);

    SDL_BindGPUGraphicsPipeline(pass, pipeline_);
    SDL_PushGPUVertexUniformData(cmd, 0, &u, sizeof(u));
    SDL_PushGPUFragmentUniformData(cmd, 0, &u, sizeof(u));
    SDL_PushGPUFragmentUniformData(cmd, 1, &sky, sizeof(sky));

    SDL_GPUTextureSamplerBinding cMaps[2] = {
        {gpu.cloudShadowMap(0), gpu.linearClamp()},
        {gpu.cloudShadowMap(1), gpu.linearClamp()},
    };
    SDL_BindGPUFragmentSamplers(pass, 0, cMaps, 2);

    SDL_GPUBufferBinding vbind{vertexBuf_, 0};
    SDL_GPUBufferBinding ibind{indexBuf_, 0};
    SDL_BindGPUVertexBuffers(pass, 0, &vbind, 1);
    SDL_BindGPUIndexBuffer(pass, &ibind, SDL_GPU_INDEXELEMENTSIZE_32BIT);
    SDL_DrawGPUIndexedPrimitives(pass, indexCount_, 1, 0, 0, 0);
    return true;
}

} // namespace derivean::render
