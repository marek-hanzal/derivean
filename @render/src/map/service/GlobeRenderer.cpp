// Cohesive 1:1 3D orbital globe renderer (space backdrop + subdivided icosahedral relief mesh + 8 lenses + weather sync, 407 lines).
#include "map/service/GlobeRenderer.hpp"
#include "sphere/fn/SphereQuery.hpp"

#include <glm/gtc/matrix_transform.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::render {
namespace {

constexpr float kTanHalfFov = GlobeRenderer::kTanHalfFov;

struct alignas(16) GlobeVertexGpu {
    glm::vec4 posElev{};   // xyz = unitPos, w = elev (m)
    glm::vec4 normWater{}; // xyz = smoothN, w = standing water head or DryWaterLevel
    glm::vec4 colCrust{};  // rgb = linear biome albedo, w = crust (m)
    glm::vec4 diag{};      // x = slope, y = tpi, z = tempC (SST on ocean), w = precip
    glm::vec4 deformation{}; // compression, extension, dominant shear, surface melt share
    glm::vec4 oceanFlow{}; // x = curEast m/s, y = curNorth m/s, z = seaIce 0..1, w = upwelling m/day
};
static_assert(sizeof(GlobeVertexGpu) == 96);

struct alignas(16) GlobeUniforms {
    glm::mat4 viewProj{1.0f};
    glm::vec4 eye{};
    glm::vec4 sun{};
    glm::vec4 right{};
    glm::vec4 up{};
    glm::vec4 forward{};
    glm::vec4 j2000X{};
    glm::vec4 j2000Y{};
    glm::vec4 j2000Z{};
    glm::vec4 auroraDipole{};
    glm::vec4 auroraParams{};
    glm::vec4 inspectParams{};
    glm::vec4 playerEcef{};
    glm::vec4 weatherParams{};
};

void globeBasis(const GlobeView& view, glm::vec3& pos, glm::vec3& right, glm::vec3& up, glm::vec3& fwd) {
    const float pitch = std::clamp(view.pitch, -1.52f, 1.52f);
    const float cp = std::cos(pitch);
    const float sp = std::sin(pitch);
    const float cy = std::cos(view.yaw);
    const float sy = std::sin(view.yaw);
    const glm::vec3 dir(cp * cy, cp * sy, sp);
    pos = dir * std::clamp(view.distance, 1.18f, 5.5f);
    fwd = -glm::normalize(pos);
    const glm::vec3 worldZ(0.0f, 0.0f, 1.0f);
    right = glm::normalize(glm::cross(fwd, worldZ));
    up = glm::normalize(glm::cross(right, fwd));
}

// Reversed-Z perspective matrix matching the exact orbital camera basis (near = 0.04, far = 20.0 -> z in [0..1]).
glm::mat4 buildGlobeViewProj(const glm::vec3& pos, const glm::vec3& right, const glm::vec3& up,
                             const glm::vec3& fwd, float aspect) {
    glm::mat4 view(1.0f);
    view[0][0] = right.x; view[1][0] = right.y; view[2][0] = right.z; view[3][0] = -glm::dot(right, pos);
    view[0][1] = up.x;    view[1][1] = up.y;    view[2][1] = up.z;    view[3][1] = -glm::dot(up, pos);
    view[0][2] = -fwd.x;  view[1][2] = -fwd.y;  view[2][2] = -fwd.z;  view[3][2] = glm::dot(fwd, pos);

    const float f = 1.0f / kTanHalfFov;
    const float nearZ = 0.04f;
    glm::mat4 proj(0.0f);
    proj[0][0] = f / std::max(aspect, 0.25f);
    proj[1][1] = f;
    proj[2][3] = -1.0f;
    proj[3][2] = nearZ; // Infinite reversed-Z: z_ndc = nearZ / viewDepth (1 at near, 0 at infinity).
    return proj * view;
}

} // namespace

bool GlobeRenderer::init(GpuContext& gpu) {
    SDL_GPUDevice* dev = gpu.device();

    // 1. Space backdrop pipeline (8K Gaia Milky Way + atmospheric limb halo, depth write OFF).
    SDL_GPUShader* bVs = loadEmbeddedShader(dev, {"shader/map/Globe.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 0});
    SDL_GPUShader* bFs = loadEmbeddedShader(dev, {"shader/map/Globe.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 1, 0, 0, 1});
    if (!bVs || !bFs) {
        if (bVs) SDL_ReleaseGPUShader(dev, bVs);
        if (bFs) SDL_ReleaseGPUShader(dev, bFs);
        return false;
    }

    SDL_GPUColorTargetDescription target{};
    target.format = gpu.swapchainFormat();

    SDL_GPUGraphicsPipelineCreateInfo bp{};
    bp.vertex_shader = bVs;
    bp.fragment_shader = bFs;
    bp.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    bp.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    bp.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    bp.depth_stencil_state.enable_depth_test = false;
    bp.depth_stencil_state.enable_depth_write = false;
    bp.target_info.color_target_descriptions = &target;
    bp.target_info.num_color_targets = 1;
    bp.target_info.depth_stencil_format = gpu.depthFormat();
    bp.target_info.has_depth_stencil_target = true;
    backdropPipeline_ = SDL_CreateGPUGraphicsPipeline(dev, &bp);
    SDL_ReleaseGPUShader(dev, bVs);
    SDL_ReleaseGPUShader(dev, bFs);
    if (!backdropPipeline_) return false;

    // 2. Relief-displaced icosahedral planet mesh pipeline (reversed-Z GREATER, back-face culled).
    SDL_GPUShader* mVs = loadEmbeddedShader(dev, {"shader/map/GlobeMesh.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 1});
    SDL_GPUShader* mFs = loadEmbeddedShader(dev, {"shader/map/GlobeMesh.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 1, 0, 0, 1});
    if (!mVs || !mFs) {
        if (mVs) SDL_ReleaseGPUShader(dev, mVs);
        if (mFs) SDL_ReleaseGPUShader(dev, mFs);
        return false;
    }

    SDL_GPUVertexBufferDescription vbufDesc{};
    vbufDesc.slot = 0;
    vbufDesc.pitch = sizeof(GlobeVertexGpu);
    vbufDesc.input_rate = SDL_GPU_VERTEXINPUTRATE_VERTEX;

    SDL_GPUVertexAttribute vattrs[6]{};
    for (uint32_t i = 0; i < 6; ++i) {
        vattrs[i].location = i;
        vattrs[i].buffer_slot = 0;
        vattrs[i].format = SDL_GPU_VERTEXELEMENTFORMAT_FLOAT4;
        vattrs[i].offset = i * uint32_t(sizeof(glm::vec4));
    }

    SDL_GPUGraphicsPipelineCreateInfo mp{};
    mp.vertex_shader = mVs;
    mp.fragment_shader = mFs;
    mp.vertex_input_state.vertex_buffer_descriptions = &vbufDesc;
    mp.vertex_input_state.num_vertex_buffers = 1;
    mp.vertex_input_state.vertex_attributes = vattrs;
    mp.vertex_input_state.num_vertex_attributes = 6;
    mp.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    mp.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    mp.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_BACK;
    mp.rasterizer_state.front_face = SDL_GPU_FRONTFACE_COUNTER_CLOCKWISE;
    mp.depth_stencil_state.enable_depth_test = true;
    mp.depth_stencil_state.enable_depth_write = true;
    mp.depth_stencil_state.compare_op = SDL_GPU_COMPAREOP_GREATER;
    mp.target_info.color_target_descriptions = &target;
    mp.target_info.num_color_targets = 1;
    mp.target_info.depth_stencil_format = gpu.depthFormat();
    mp.target_info.has_depth_stencil_target = true;
    meshPipeline_ = SDL_CreateGPUGraphicsPipeline(dev, &mp);
    SDL_ReleaseGPUShader(dev, mVs);
    SDL_ReleaseGPUShader(dev, mFs);
    if (!meshPipeline_) return false;

    const uint8_t fallbackWx[4] = {0, 0, 178, 102};
    weatherAtlas_ = createTextureRgba8(dev, fallbackWx, 1, 1, false);
    weatherAtlasW_ = weatherAtlas_ ? 1u : 0u;
    weatherAtlasH_ = weatherAtlas_ ? 1u : 0u;
    return weatherAtlas_ != nullptr;
}

void GlobeRenderer::reset(SDL_GPUDevice* device) {
    hasWeather_ = false;
    if (device) {
        if (vertexBuf_) { SDL_ReleaseGPUBuffer(device, vertexBuf_); vertexBuf_ = nullptr; }
        if (indexBuf_) { SDL_ReleaseGPUBuffer(device, indexBuf_); indexBuf_ = nullptr; }
    }
    indexCount_ = 0;
}

void GlobeRenderer::destroy(SDL_GPUDevice* device) {
    if (!device) return;
    if (backdropPipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, backdropPipeline_); backdropPipeline_ = nullptr; }
    if (meshPipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, meshPipeline_); meshPipeline_ = nullptr; }
    if (vertexBuf_) { SDL_ReleaseGPUBuffer(device, vertexBuf_); vertexBuf_ = nullptr; }
    if (indexBuf_) { SDL_ReleaseGPUBuffer(device, indexBuf_); indexBuf_ = nullptr; }
    if (weatherAtlas_) { SDL_ReleaseGPUTexture(device, weatherAtlas_); weatherAtlas_ = nullptr; }
    if (weatherStaging_) { SDL_ReleaseGPUTransferBuffer(device, weatherStaging_); weatherStaging_ = nullptr; }
    weatherStagingCap_ = 0;
    weatherAtlasW_ = 0;
    weatherAtlasH_ = 0;
    indexCount_ = 0;
}

void GlobeRenderer::bakePlanet(SDL_GPUDevice* device, const derivean::sim::SphereWorld& world) {
    if (!device) return;
    const derivean::sim::GlobeMeshData mesh = derivean::sim::buildGlobeMesh(world);
    uploadPlanetMesh(device, mesh);
}

void GlobeRenderer::uploadPlanetMesh(SDL_GPUDevice* device, const derivean::sim::GlobeMeshData& mesh) {
    if (!device) return;
    const size_t nVerts = mesh.elevations.size();
    if (nVerts == 0 || mesh.indices.empty()) return;

    std::vector<GlobeVertexGpu> verts(nVerts);
    for (size_t i = 0; i < nVerts; ++i) {
        auto& v = verts[i];
        v.posElev = glm::vec4(mesh.positions[i * 3 + 0], mesh.positions[i * 3 + 1], mesh.positions[i * 3 + 2], mesh.elevations[i]);
        v.normWater = glm::vec4(mesh.normals[i * 3 + 0], mesh.normals[i * 3 + 1], mesh.normals[i * 3 + 2], mesh.waterLevel[i]);
        v.colCrust = glm::vec4(mesh.colors[i * 3 + 0], mesh.colors[i * 3 + 1], mesh.colors[i * 3 + 2], mesh.crust[i]);
        v.diag = glm::vec4(mesh.diagnostics[i * 4 + 0], mesh.diagnostics[i * 4 + 1], mesh.diagnostics[i * 4 + 2], mesh.diagnostics[i * 4 + 3]);
        v.deformation = glm::vec4(mesh.tectonics[i * 3 + 0], mesh.tectonics[i * 3 + 1], mesh.tectonics[i * 3 + 2], mesh.meltShare[i]);
        if (mesh.oceanFlow.size() >= (i + 1) * 4) {
            v.oceanFlow = glm::vec4(mesh.oceanFlow[i * 4 + 0], mesh.oceanFlow[i * 4 + 1], mesh.oceanFlow[i * 4 + 2], mesh.oceanFlow[i * 4 + 3]);
        }
    }

    SDL_GPUBuffer* vb = createBufferWithData(device, SDL_GPU_BUFFERUSAGE_VERTEX, verts.data(),
                                             uint32_t(verts.size() * sizeof(GlobeVertexGpu)));
    SDL_GPUBuffer* ib = createBufferWithData(device, SDL_GPU_BUFFERUSAGE_INDEX, mesh.indices.data(),
                                             uint32_t(mesh.indices.size() * sizeof(uint32_t)));
    if (vb && ib) {
        if (vertexBuf_) SDL_ReleaseGPUBuffer(device, vertexBuf_);
        if (indexBuf_) SDL_ReleaseGPUBuffer(device, indexBuf_);
        vertexBuf_ = vb;
        indexBuf_ = ib;
        indexCount_ = uint32_t(mesh.indices.size());
        planetRadius_ = float(mesh.radius);
        seaLevel_ = float(mesh.seaLevel);
        const float hot = std::clamp((float(mesh.surfaceKelvin) - 900.0f) / 800.0f, 0.0f, 1.0f);
        thermalGlow_ = hot * hot * (3.0f - 2.0f * hot);
    } else {
        if (vb) SDL_ReleaseGPUBuffer(device, vb);
        if (ib) SDL_ReleaseGPUBuffer(device, ib);
    }
}

void GlobeRenderer::syncWeather(SDL_GPUDevice* device, SDL_GPUCopyPass* copy, const derivean::GlobalWeatherMap& wx) {
    if (!device || wx.width <= 0 || wx.height <= 0 || wx.data.size() < size_t(wx.width) * size_t(wx.height) * 4u) return;
    const uint32_t w = uint32_t(wx.width);
    const uint32_t h = uint32_t(wx.height);
    if (copy) {
        if (!weatherAtlas_ || weatherAtlasW_ != w || weatherAtlasH_ != h) {
            if (weatherAtlas_) SDL_ReleaseGPUTexture(device, weatherAtlas_);
            SDL_GPUTextureCreateInfo tinfo{};
            tinfo.type = SDL_GPU_TEXTURETYPE_2D;
            tinfo.format = SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM;
            tinfo.usage = SDL_GPU_TEXTUREUSAGE_SAMPLER;
            tinfo.width = w;
            tinfo.height = h;
            tinfo.layer_count_or_depth = 1;
            tinfo.num_levels = 1;
            tinfo.sample_count = SDL_GPU_SAMPLECOUNT_1;
            weatherAtlas_ = SDL_CreateGPUTexture(device, &tinfo);
            weatherAtlasW_ = weatherAtlas_ ? w : 0u;
            weatherAtlasH_ = weatherAtlas_ ? h : 0u;
        }
        if (weatherAtlas_ && uploadTextureRgba8(device, copy, weatherStaging_, weatherStagingCap_,
                                                weatherAtlas_, wx.data.data(), w, h)) {
            hasWeather_ = true;
            weatherTemperatureScale_ = wx.temperatureScale;
        }
        return;
    }
    SDL_GPUTexture* tex = createTextureRgba8(device, wx.data.data(), w, h, false);
    if (tex) {
        if (weatherAtlas_) SDL_ReleaseGPUTexture(device, weatherAtlas_);
        weatherAtlas_ = tex;
        weatherAtlasW_ = w;
        weatherAtlasH_ = h;
        hasWeather_ = true;
        weatherTemperatureScale_ = wx.temperatureScale;
    }
}

std::optional<derivean::sim::Vec3> GlobeRenderer::raycast(float normX, float normY, float aspect, const GlobeView& view) {
    glm::vec3 ro, right, up, fwd;
    globeBasis(view, ro, right, up, fwd);
    const float ndcX = normX * 2.0f - 1.0f;
    const float ndcY = 1.0f - normY * 2.0f;
    const glm::vec3 rd = glm::normalize(fwd + right * (ndcX * aspect * kTanHalfFov) + up * (ndcY * kTanHalfFov));

    const float b = glm::dot(ro, rd);
    const float c = glm::dot(ro, ro) - 1.0f;
    const float disc = b * b - c;
    if (disc < 0.0f) return std::nullopt;
    const float t = -b - std::sqrt(disc);
    if (t <= 0.0f) return std::nullopt;
    const glm::vec3 hit = glm::normalize(ro + rd * t);
    return derivean::sim::Vec3{double(hit.x), double(hit.y), double(hit.z)};
}

GlobeScreenPin GlobeRenderer::project(const derivean::sim::Vec3& unitEcef, float aspect, const GlobeView& view) {
    if (!std::isfinite(aspect)) return {};
    glm::vec3 ro, right, up, fwd;
    globeBasis(view, ro, right, up, fwd);
    glm::vec3 p(float(unitEcef.x), float(unitEcef.y), float(unitEcef.z));
    const float plen = glm::length(p);
    if (!(plen >= 1e-5f)) return {};
    p /= plen;

    // Exact tangent-horizon occlusion on unit sphere: visible iff dot(p, ro) > 1.0 (with limb margin).
    if (!(glm::dot(p, ro) > 1.04f)) return {};

    const glm::vec3 rel = p - ro;
    const float z = glm::dot(rel, fwd);
    if (!(z > 0.05f)) return {};

    const float effAspect = std::max(aspect, 0.25f);
    const float ndcX = glm::dot(rel, right) / (z * kTanHalfFov * effAspect);
    const float ndcY = glm::dot(rel, up) / (z * kTanHalfFov);
    const float nx = ndcX * 0.5f + 0.5f;
    const float ny = 0.5f - ndcY * 0.5f;
    if (!(nx >= 0.01f && nx <= 0.99f && ny >= 0.01f && ny <= 0.99f)) return {};
    return {nx, ny, true};
}

void GlobeRenderer::draw(SDL_GPUCommandBuffer* cmd, SDL_GPUTexture* swapchain, const GpuContext& gpu,
                         SDL_GPUTexture* sharedMilkyWay, const derivean::Frame* frame,
                         const GlobeView& view, float aspect, float elapsedSec) {
    glm::vec3 ro, right, up, fwd;
    globeBasis(view, ro, right, up, fwd);

    glm::vec3 sunEcef = glm::normalize(glm::vec3(0.75f, -0.55f, 0.36f));
    glm::vec3 playerEcef(0.0f, 0.0f, 1.0f);
    float showPlayerPin = 0.0f;
    glm::vec3 dipole(0.0f, 0.0f, 1.0f);
    float ovalLatRad = 1.2f;
    float ovalWidthRad = 0.08f;
    float auroraIntensity = 0.0f;
    float auroraOxygen = 0.7f;
    glm::vec3 j2000X(1.0f, 0.0f, 0.0f);
    glm::vec3 j2000Y(0.0f, 1.0f, 0.0f);
    glm::vec3 j2000Z(0.0f, 0.0f, 1.0f);

    if (frame) {
        const glm::vec3 east(float(frame->sphere.east[0]), float(frame->sphere.east[1]), float(frame->sphere.east[2]));
        const glm::vec3 upE(float(frame->sphere.up[0]), float(frame->sphere.up[1]), float(frame->sphere.up[2]));
        const glm::vec3 south(float(frame->sphere.south[0]), float(frame->sphere.south[1]), float(frame->sphere.south[2]));
        sunEcef = east * float(frame->sun[0]) + upE * float(frame->sun[1]) + south * float(frame->sun[2]);
        if (glm::length(sunEcef) < 1e-4f) sunEcef = glm::vec3(1.0f, 0.0f, 0.0f);
        sunEcef = glm::normalize(sunEcef);

        playerEcef = glm::vec3(float(frame->sphere.ecefEye[0]), float(frame->sphere.ecefEye[1]), float(frame->sphere.ecefEye[2]));
        if (glm::length(playerEcef) > 1.0f) playerEcef = glm::normalize(playerEcef);
        else playerEcef = upE;
        showPlayerPin = 1.0f;

        const auto& au = frame->celestial.aurora;
        dipole = glm::vec3(float(au.dipoleNorthEcef[0]), float(au.dipoleNorthEcef[1]), float(au.dipoleNorthEcef[2]));
        if (glm::length(dipole) < 1e-4f) dipole = glm::vec3(0.0f, 0.0f, 1.0f);
        dipole = glm::normalize(dipole);
        ovalLatRad = float(au.ovalLatRad);
        ovalWidthRad = float(au.ovalWidthRad);
        auroraIntensity = float(au.intensity);
        auroraOxygen = float(au.oxygenShare);
        j2000X = glm::vec3(float(frame->celestial.j2000EcefX[0]), float(frame->celestial.j2000EcefX[1]), float(frame->celestial.j2000EcefX[2]));
        j2000Y = glm::vec3(float(frame->celestial.j2000EcefY[0]), float(frame->celestial.j2000EcefY[1]), float(frame->celestial.j2000EcefY[2]));
        j2000Z = glm::vec3(float(frame->celestial.j2000EcefZ[0]), float(frame->celestial.j2000EcefZ[1]), float(frame->celestial.j2000EcefZ[2]));
    }

    GlobeUniforms gu{};
    gu.viewProj = buildGlobeViewProj(ro, right, up, fwd, aspect);
    gu.eye = glm::vec4(ro, std::max(aspect, 0.25f));
    gu.sun = glm::vec4(sunEcef, seaLevel_);
    gu.right = glm::vec4(right, kTanHalfFov);
    gu.up = glm::vec4(up, thermalGlow_);
    gu.forward = glm::vec4(fwd, planetRadius_);
    gu.j2000X = glm::vec4(j2000X, float(gpu.width()));
    gu.j2000Y = glm::vec4(j2000Y, float(gpu.height()));
    gu.j2000Z = glm::vec4(j2000Z, view.showPlates ? 1.0f : 0.0f);
    gu.auroraDipole = glm::vec4(dipole, ovalLatRad);
    gu.auroraParams = glm::vec4(ovalWidthRad, auroraIntensity, auroraOxygen, elapsedSec);
    gu.inspectParams = glm::vec4(float(std::clamp(view.lens, 0, 7)), view.showGrid ? 1.0f : 0.0f,
                                 view.unlit ? 1.0f : 0.0f, (frame && hasWeather_) ? 1.0f : 0.0f);
    gu.playerEcef = glm::vec4(playerEcef, showPlayerPin);
    gu.weatherParams.x = weatherTemperatureScale_;

    SDL_GPUColorTargetInfo colorTarget{};
    colorTarget.texture = swapchain;
    colorTarget.load_op = SDL_GPU_LOADOP_DONT_CARE;
    colorTarget.store_op = SDL_GPU_STOREOP_STORE;

    SDL_GPUDepthStencilTargetInfo depthTarget{};
    depthTarget.texture = gpu.sceneDepth();
    depthTarget.clear_depth = 0.0f; // Reversed-Z: 0.0 = far plane.
    depthTarget.load_op = SDL_GPU_LOADOP_CLEAR;
    depthTarget.store_op = SDL_GPU_STOREOP_DONT_CARE;

    SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(cmd, &colorTarget, 1, &depthTarget);

    // 1. Space backdrop (8K NASA Gaia Milky Way + orbital limb halo).
    SDL_BindGPUGraphicsPipeline(pass, backdropPipeline_);
    SDL_PushGPUFragmentUniformData(cmd, 0, &gu, sizeof(gu));
    SDL_GPUTextureSamplerBinding mwBind{sharedMilkyWay ? sharedMilkyWay : weatherAtlas_, gpu.linearWrap()};
    SDL_BindGPUFragmentSamplers(pass, 0, &mwBind, 1);
    SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);

    // 2. Relief-displaced subdivided icosahedral planet mesh with all 8 analytical lenses.
    if (vertexBuf_ && indexBuf_ && indexCount_ > 0) {
        SDL_BindGPUGraphicsPipeline(pass, meshPipeline_);
        SDL_PushGPUVertexUniformData(cmd, 0, &gu, sizeof(gu));
        SDL_PushGPUFragmentUniformData(cmd, 0, &gu, sizeof(gu));
        SDL_GPUTextureSamplerBinding wxBind{weatherAtlas_, gpu.linearClamp()};
        SDL_BindGPUFragmentSamplers(pass, 0, &wxBind, 1);
        SDL_GPUBufferBinding vbind{vertexBuf_, 0};
        SDL_GPUBufferBinding ibind{indexBuf_, 0};
        SDL_BindGPUVertexBuffers(pass, 0, &vbind, 1);
        SDL_BindGPUIndexBuffer(pass, &ibind, SDL_GPU_INDEXELEMENTSIZE_32BIT);
        SDL_DrawGPUIndexedPrimitives(pass, indexCount_, 1, 0, 0, 0);
    }

    SDL_EndGPURenderPass(pass);
}

} // namespace derivean::render
