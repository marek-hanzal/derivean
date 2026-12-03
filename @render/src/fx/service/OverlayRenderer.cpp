// Cohesive Jolt falling debris, sand/water/foam particle, and aimed voxel brush highlight renderer (322 lines).
#include "fx/service/OverlayRenderer.hpp"
#include "voxel/constant/Materials.hpp"

#include <glm/gtc/quaternion.hpp>

#include <algorithm>
#include <cmath>
#include <cstring>

namespace derivean::render {
namespace {

struct OverlayVertex {
    glm::vec3 pos{};
    glm::vec3 normal{};
    glm::vec4 color{};
};

struct alignas(16) OverlayUniforms {
    glm::mat4 viewProj{1.0f};
    glm::vec4 eyeAndRadius{};
};

float srgbToLin(float c) {
    return c <= 0.04045f ? c / 12.92f : std::pow((c + 0.055f) / 1.055f, 2.4f);
}

glm::vec3 materialColor(uint32_t matId) {
    matId &= ~uint32_t(material::MoltenPhase);
    if (matId >= derivean::Materials.size()) return glm::vec3(0.45f);
    const uint32_t hex = derivean::Materials[matId].color;
    return glm::vec3(
        srgbToLin(float((hex >> 16) & 0xFFu) / 255.0f),
        srgbToLin(float((hex >> 8) & 0xFFu) / 255.0f),
        srgbToLin(float(hex & 0xFFu) / 255.0f));
}

void pushBox(std::vector<OverlayVertex>& out, glm::vec3 mn, glm::vec3 mx, glm::vec4 col) {
    const glm::vec3 faces[6][4] = {
        {{mx.x, mn.y, mn.z}, {mx.x, mx.y, mn.z}, {mx.x, mx.y, mx.z}, {mx.x, mn.y, mx.z}},
        {{mn.x, mn.y, mx.z}, {mn.x, mx.y, mx.z}, {mn.x, mx.y, mn.z}, {mn.x, mn.y, mn.z}},
        {{mn.x, mx.y, mn.z}, {mn.x, mx.y, mx.z}, {mx.x, mx.y, mx.z}, {mx.x, mx.y, mn.z}},
        {{mn.x, mn.y, mx.z}, {mn.x, mn.y, mn.z}, {mx.x, mn.y, mn.z}, {mx.x, mn.y, mx.z}},
        {{mn.x, mn.y, mx.z}, {mx.x, mn.y, mx.z}, {mx.x, mx.y, mx.z}, {mn.x, mx.y, mx.z}},
        {{mx.x, mn.y, mn.z}, {mn.x, mn.y, mn.z}, {mn.x, mx.y, mn.z}, {mx.x, mx.y, mn.z}},
    };
    const glm::vec3 norms[6] = {
        {1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}
    };
    for (int f = 0; f < 6; ++f) {
        out.push_back({faces[f][0], norms[f], col});
        out.push_back({faces[f][1], norms[f], col});
        out.push_back({faces[f][2], norms[f], col});
        out.push_back({faces[f][0], norms[f], col});
        out.push_back({faces[f][2], norms[f], col});
        out.push_back({faces[f][3], norms[f], col});
    }
}

void pushWireBox(std::vector<OverlayVertex>& out, glm::vec3 mn, glm::vec3 mx, float t, glm::vec4 col) {
    // 12 crisp glowing edge bars around the aimed voxel cell.
    pushBox(out, {mn.x, mn.y, mn.z}, {mx.x, mn.y + t, mn.z + t}, col);
    pushBox(out, {mn.x, mx.y - t, mn.z}, {mx.x, mx.y, mn.z + t}, col);
    pushBox(out, {mn.x, mn.y, mx.z - t}, {mx.x, mn.y + t, mx.z}, col);
    pushBox(out, {mn.x, mx.y - t, mx.z - t}, {mx.x, mx.y, mx.z}, col);

    pushBox(out, {mn.x, mn.y, mn.z}, {mn.x + t, mx.y, mn.z + t}, col);
    pushBox(out, {mx.x - t, mn.y, mn.z}, {mx.x, mx.y, mn.z + t}, col);
    pushBox(out, {mn.x, mn.y, mx.z - t}, {mn.x + t, mx.y, mx.z}, col);
    pushBox(out, {mx.x - t, mn.y, mx.z - t}, {mx.x, mx.y, mx.z}, col);

    pushBox(out, {mn.x, mn.y, mn.z}, {mn.x + t, mn.y + t, mx.z}, col);
    pushBox(out, {mx.x - t, mn.y, mn.z}, {mx.x, mn.y + t, mx.z}, col);
    pushBox(out, {mn.x, mx.y - t, mn.z}, {mn.x + t, mx.y, mx.z}, col);
    pushBox(out, {mx.x - t, mx.y - t, mn.z}, {mx.x, mx.y, mx.z}, col);
}

} // namespace

bool OverlayRenderer::init(GpuContext& gpu) {
    SDL_GPUDevice* dev = gpu.device();
    SDL_GPUShader* vs = loadEmbeddedShader(dev, {"shader/fx/Overlay.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 1});
    SDL_GPUShader* fs = loadEmbeddedShader(dev, {"shader/fx/Overlay.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 0, 0, 0, 1});
    if (!vs || !fs) {
        if (vs) SDL_ReleaseGPUShader(dev, vs);
        if (fs) SDL_ReleaseGPUShader(dev, fs);
        return false;
    }

    SDL_GPUVertexBufferDescription vb{};
    vb.slot = 0;
    vb.pitch = sizeof(OverlayVertex);
    vb.input_rate = SDL_GPU_VERTEXINPUTRATE_VERTEX;

    SDL_GPUVertexAttribute attrs[3]{};
    attrs[0] = {0, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT3, 0};
    attrs[1] = {1, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT3, uint32_t(offsetof(OverlayVertex, normal))};
    attrs[2] = {2, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT4, uint32_t(offsetof(OverlayVertex, color))};

    SDL_GPUColorTargetDescription solidTarget{};
    solidTarget.format = gpu.hdrFormat();

    SDL_GPUGraphicsPipelineCreateInfo sp{};
    sp.vertex_shader = vs;
    sp.fragment_shader = fs;
    sp.vertex_input_state = {&vb, 1, attrs, 3};
    sp.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    sp.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    sp.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    sp.depth_stencil_state.enable_depth_test = true;
    sp.depth_stencil_state.enable_depth_write = true;
    sp.depth_stencil_state.compare_op = SDL_GPU_COMPAREOP_GREATER;
    sp.target_info.color_target_descriptions = &solidTarget;
    sp.target_info.num_color_targets = 1;
    sp.target_info.depth_stencil_format = gpu.depthFormat();
    sp.target_info.has_depth_stencil_target = true;
    solidPipeline_ = SDL_CreateGPUGraphicsPipeline(dev, &sp);

    SDL_GPUColorTargetDescription blendTarget = solidTarget;
    blendTarget.blend_state.enable_blend = true;
    blendTarget.blend_state.src_color_blendfactor = SDL_GPU_BLENDFACTOR_SRC_ALPHA;
    blendTarget.blend_state.dst_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
    blendTarget.blend_state.color_blend_op = SDL_GPU_BLENDOP_ADD;
    blendTarget.blend_state.src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
    blendTarget.blend_state.dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
    blendTarget.blend_state.alpha_blend_op = SDL_GPU_BLENDOP_ADD;

    SDL_GPUGraphicsPipelineCreateInfo bp = sp;
    bp.depth_stencil_state.enable_depth_write = false;
    bp.target_info.color_target_descriptions = &blendTarget;
    blendPipeline_ = SDL_CreateGPUGraphicsPipeline(dev, &bp);

    SDL_ReleaseGPUShader(dev, vs);
    SDL_ReleaseGPUShader(dev, fs);
    return solidPipeline_ && blendPipeline_;
}

void OverlayRenderer::resetWorld() {
    debris_.clear();
    solidVertCount_ = 0;
    blendVertCount_ = 0;
}

void OverlayRenderer::destroy(SDL_GPUDevice* device) {
    if (!device) return;
    if (solidPipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, solidPipeline_); solidPipeline_ = nullptr; }
    if (blendPipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, blendPipeline_); blendPipeline_ = nullptr; }
    if (vbuf_) { SDL_ReleaseGPUBuffer(device, vbuf_); vbuf_ = nullptr; }
    vbufCapacityBytes_ = 0;
    resetWorld();
}

void OverlayRenderer::prepareFrame(const derivean::Frame& frame, const CameraMatrices& cam,
                                   SDL_GPUDevice* device, SDL_GPUCopyPass* copyPass,
                                   std::vector<SDL_GPUTransferBuffer*>& frameStaging) {
    if (frame.sphere.recentered) debris_.clear();

    // 1. Maintain Jolt dynamic debris meshes & poses.
    for (uint32_t id : frame.retired) debris_.erase(id);
    for (const auto& sp : frame.spawned) {
        DebrisPiece piece{};
        const size_t nFaces = sp.faces.size() / derivean::FaceWords;
        piece.quads.reserve(nFaces);
        const float vs = float(derivean::VoxelSize);
        for (size_t i = 0; i < nFaces; ++i) {
            const size_t at = i * derivean::FaceWords;
            const int axis = sp.faces[at + 0];
            const float sign = sp.faces[at + 1] < 0 ? -1.0f : 1.0f;
            const float p = float(sp.faces[at + 2]) * vs;
            const float u0 = float(sp.faces[at + 3]) * vs;
            const float v0 = float(sp.faces[at + 4]) * vs;
            const float u1 = u0 + float(sp.faces[at + 5]) * vs;
            const float v1 = v0 + float(sp.faces[at + 6]) * vs;
            const uint32_t mat = uint32_t(sp.faces[at + 7]) & 255u;
            auto pt = [&](float u, float v) -> glm::vec3 {
                if (axis == 0) return {p, u, v};
                if (axis == 1) return {v, p, u};
                return {u, v, p};
            };
            DebrisQuad q{};
            q.localVerts[0] = pt(u0, v0);
            q.localVerts[1] = pt(u1, v0);
            q.localVerts[2] = pt(u1, v1);
            q.localVerts[3] = pt(u0, v1);
            q.normal = (axis == 0) ? glm::vec3(sign, 0, 0) : ((axis == 1) ? glm::vec3(0, sign, 0) : glm::vec3(0, 0, sign));
            q.color = materialColor(mat);
            piece.quads.push_back(q);
        }
        debris_[sp.id] = std::move(piece);
    }
    for (const auto& dp : frame.debris) {
        if (auto it = debris_.find(dp.id); it != debris_.end()) {
            it->second.pose = dp.pose;
            it->second.hasPose = true;
        }
    }

    std::vector<OverlayVertex> verts;

    // 2. Emit solid Jolt falling debris quads in render space.
    for (const auto& [id, piece] : debris_) {
        if (!piece.hasPose || piece.quads.empty()) continue;
        const glm::vec3 pos(
            float(piece.pose.position[0] - cam.renderOrigin[0]),
            float(piece.pose.position[1] - cam.renderOrigin[1]),
            float(piece.pose.position[2] - cam.renderOrigin[2]));
        const glm::quat rot(piece.pose.rotation[3], piece.pose.rotation[0], piece.pose.rotation[1], piece.pose.rotation[2]);
        for (const auto& q : piece.quads) {
            const glm::vec3 n = rot * q.normal;
            const glm::vec4 c(q.color, 1.0f);
            const glm::vec3 v0 = pos + rot * q.localVerts[0];
            const glm::vec3 v1 = pos + rot * q.localVerts[1];
            const glm::vec3 v2 = pos + rot * q.localVerts[2];
            const glm::vec3 v3 = pos + rot * q.localVerts[3];
            verts.push_back({v0, n, c}); verts.push_back({v1, n, c}); verts.push_back({v2, n, c});
            verts.push_back({v0, n, c}); verts.push_back({v2, n, c}); verts.push_back({v3, n, c});
        }
    }

    // 3. Emit opaque granular/1/16 particles in the solid pass (material-accurate colors),
    //    then translucent water/foam particles in the blended pass.
    const size_t nParts = std::min<size_t>(frame.particles.size() / 5u, 2048u);
    const glm::vec3 pBase(
        float(frame.particleOrigin[0] - cam.renderOrigin[0]),
        float(frame.particleOrigin[1] - cam.renderOrigin[1]),
        float(frame.particleOrigin[2] - cam.renderOrigin[2]));
    const auto isOpaqueKind = [](int kind) {
        return kind == int(derivean::ParticleKind::Sand)
            || kind == int(derivean::ParticleKind::Snow)
            || kind == int(derivean::ParticleKind::Ash)
            || kind == int(derivean::ParticleKind::Soil)
            || kind == int(derivean::ParticleKind::Lava);
    };
    for (size_t i = 0; i < nParts; ++i) {
        const int kind = int(std::lround(frame.particles[i * 5 + 4]));
        if (!isOpaqueKind(kind)) continue;
        const float px = pBase.x + frame.particles[i * 5 + 0];
        const float py = pBase.y + frame.particles[i * 5 + 1];
        const float pz = pBase.z + frame.particles[i * 5 + 2];
        const float half = std::max(frame.particles[i * 5 + 3] * 0.5f, 0.025f);
        glm::vec4 col(0.62f, 0.52f, 0.34f, 1.0f);
        if (kind == int(derivean::ParticleKind::Snow)) col = glm::vec4(0.88f, 0.91f, 0.95f, 1.0f);
        else if (kind == int(derivean::ParticleKind::Ash)) col = glm::vec4(0.14f, 0.14f, 0.15f, 1.0f);
        else if (kind == int(derivean::ParticleKind::Soil)) col = glm::vec4(0.24f, 0.17f, 0.11f, 1.0f);
        else if (kind == int(derivean::ParticleKind::Lava)) col = glm::vec4(1.00f, 0.38f, 0.06f, 1.0f);
        pushBox(verts, {px - half, py - half, pz - half}, {px + half, py + half, pz + half}, col);
    }
    solidVertCount_ = uint32_t(verts.size());

    // 4. Emit translucent water/foam particles + glowing aimed voxel brush target box (`frame.target`).
    blendVertOffset_ = solidVertCount_;
    for (size_t i = 0; i < nParts; ++i) {
        const int kind = int(std::lround(frame.particles[i * 5 + 4]));
        if (isOpaqueKind(kind)) continue;
        const float px = pBase.x + frame.particles[i * 5 + 0];
        const float py = pBase.y + frame.particles[i * 5 + 1];
        const float pz = pBase.z + frame.particles[i * 5 + 2];
        const float half = std::max(frame.particles[i * 5 + 3] * 0.5f, 0.025f);
        const glm::vec4 col = (kind == int(derivean::ParticleKind::Foam))
            ? glm::vec4(0.88f, 0.92f, 0.96f, 0.85f)
            : glm::vec4(0.14f, 0.42f, 0.68f, 0.80f);
        pushBox(verts, {px - half, py - half, pz - half}, {px + half, py + half, pz + half}, col);
    }
    if (frame.target) {
        const double vs = derivean::VoxelSize;
        const float coverRise = float(frame.target->coverSteps) * float(derivean::CoverStepHeight);
        const glm::vec3 mn(
            float(double(frame.target->voxel.x) * vs - cam.renderOrigin[0]) - 0.004f,
            float(double(frame.target->voxel.y) * vs - cam.renderOrigin[1]) - 0.004f,
            float(double(frame.target->voxel.z) * vs - cam.renderOrigin[2]) - 0.004f);
        const glm::vec3 mx = mn + glm::vec3(float(vs) + 0.008f, float(vs) + coverRise + 0.008f, float(vs) + 0.008f);
        // Negative alpha signals unlit emissive wireframe highlight in Overlay.frag.slang.
        pushWireBox(verts, mn, mx, 0.009f, glm::vec4(0.95f, 0.98f, 1.0f, -0.78f));
    }
    blendVertCount_ = uint32_t(verts.size()) - blendVertOffset_;

    if (verts.empty()) return;
    const uint32_t byteSize = uint32_t(verts.size() * sizeof(OverlayVertex));
    if (!vbuf_ || byteSize > vbufCapacityBytes_) {
        if (vbuf_) SDL_ReleaseGPUBuffer(device, vbuf_);
        vbufCapacityBytes_ = std::max(byteSize + (byteSize >> 1), 65536u);
        SDL_GPUBufferCreateInfo binfo{SDL_GPU_BUFFERUSAGE_VERTEX, vbufCapacityBytes_, 0};
        vbuf_ = SDL_CreateGPUBuffer(device, &binfo);
    }
    if (!vbuf_) return;
    SDL_GPUTransferBufferCreateInfo tinfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, byteSize, 0};
    if (SDL_GPUTransferBuffer* tb = SDL_CreateGPUTransferBuffer(device, &tinfo)) {
        if (void* dst = SDL_MapGPUTransferBuffer(device, tb, false)) {
            std::memcpy(dst, verts.data(), byteSize);
            SDL_UnmapGPUTransferBuffer(device, tb);
            SDL_GPUTransferBufferLocation src{tb, 0};
            SDL_GPUBufferRegion region{vbuf_, 0, byteSize};
            SDL_UploadToGPUBuffer(copyPass, &src, &region, false);
            frameStaging.push_back(tb);
        } else {
            SDL_ReleaseGPUTransferBuffer(device, tb);
        }
    }
}

void OverlayRenderer::draw(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass,
                           const CameraMatrices& cam, const SkyUniforms& sky) {
    if (!vbuf_ || (solidVertCount_ == 0 && blendVertCount_ == 0)) return;
    OverlayUniforms ov{cam.viewProj, glm::vec4(cam.eyeRender, sky.skyGlowAndRadius.w)};
    SDL_PushGPUVertexUniformData(cmd, 0, &ov, sizeof(ov));
    SDL_PushGPUFragmentUniformData(cmd, 0, &sky, sizeof(sky));
    SDL_GPUBufferBinding vbind{vbuf_, 0};

    if (solidVertCount_ > 0) {
        SDL_BindGPUGraphicsPipeline(pass, solidPipeline_);
        SDL_BindGPUVertexBuffers(pass, 0, &vbind, 1);
        SDL_DrawGPUPrimitives(pass, solidVertCount_, 1, 0, 0);
    }
    if (blendVertCount_ > 0) {
        SDL_BindGPUGraphicsPipeline(pass, blendPipeline_);
        SDL_BindGPUVertexBuffers(pass, 0, &vbind, 1);
        SDL_DrawGPUPrimitives(pass, blendVertCount_, 1, blendVertOffset_, 0);
    }
}

} // namespace derivean::render
