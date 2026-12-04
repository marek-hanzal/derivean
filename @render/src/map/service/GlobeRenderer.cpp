// Cohesive 1:1 3D orbital globe & 2:1 flat equirectangular map renderer (563 lines).
#include "map/service/GlobeRenderer.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "planet/fn/GlobeMesh.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include <glm/gtc/matrix_transform.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::render {
namespace {

constexpr float kTanHalfFov = GlobeRenderer::kTanHalfFov;
constexpr float kPi = 3.14159265358979323846f;
constexpr float kTwoPi = 6.28318530717958647692f;

float wrapPi(float angle) {
    return std::remainder(angle, kTwoPi);
}

struct alignas(16) GlobeVertexGpu {
    glm::vec4 posElev{};   // xyz = unitPos, w = elev (m)
    glm::vec4 normWater{}; // xyz = smoothN, w = standing water head or DryWaterLevel
    glm::vec4 colCrust{};  // rgb = linear biome albedo, w = crust (m)
    glm::vec4 diag{};      // x = slope, y = tpi, z = tempC (SST on ocean), w = precip
    glm::vec4 deformation{}; // compression, extension, dominant shear, surface melt share
    glm::vec4 oceanFlow{}; // x = curEast m/s, y = curNorth m/s, z = seaIce 0..1, w = upwelling m/day
    glm::vec4 mapMeta{};   // x = lon (rad), y = lat (rad), z = 0, w = 0
};
static_assert(sizeof(GlobeVertexGpu) == 112);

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
    glm::vec4 flatParams{};
    glm::vec4 flatScale{};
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

    SDL_GPUVertexAttribute vattrs[7]{};
    for (uint32_t i = 0; i < 7; ++i) {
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
    mp.vertex_input_state.num_vertex_attributes = 7;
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

    // 2b. Flat equirectangular strip map pipeline (same shaders, no backface cull or depth write).
    SDL_GPUGraphicsPipelineCreateInfo fp = mp;
    fp.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    fp.depth_stencil_state.enable_depth_test = false;
    fp.depth_stencil_state.enable_depth_write = false;
    flatMeshPipeline_ = SDL_CreateGPUGraphicsPipeline(dev, &fp);

    SDL_ReleaseGPUShader(dev, mVs);
    SDL_ReleaseGPUShader(dev, mFs);
    if (!meshPipeline_ || !flatMeshPipeline_) return false;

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
        if (flatVertexBuf_) { SDL_ReleaseGPUBuffer(device, flatVertexBuf_); flatVertexBuf_ = nullptr; }
        if (flatIndexBuf_) { SDL_ReleaseGPUBuffer(device, flatIndexBuf_); flatIndexBuf_ = nullptr; }
    }
    indexCount_ = 0;
    flatIndexCount_ = 0;
}

void GlobeRenderer::destroy(SDL_GPUDevice* device) {
    if (!device) return;
    if (backdropPipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, backdropPipeline_); backdropPipeline_ = nullptr; }
    if (meshPipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, meshPipeline_); meshPipeline_ = nullptr; }
    if (flatMeshPipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, flatMeshPipeline_); flatMeshPipeline_ = nullptr; }
    if (vertexBuf_) { SDL_ReleaseGPUBuffer(device, vertexBuf_); vertexBuf_ = nullptr; }
    if (indexBuf_) { SDL_ReleaseGPUBuffer(device, indexBuf_); indexBuf_ = nullptr; }
    if (flatVertexBuf_) { SDL_ReleaseGPUBuffer(device, flatVertexBuf_); flatVertexBuf_ = nullptr; }
    if (flatIndexBuf_) { SDL_ReleaseGPUBuffer(device, flatIndexBuf_); flatIndexBuf_ = nullptr; }
    if (weatherAtlas_) { SDL_ReleaseGPUTexture(device, weatherAtlas_); weatherAtlas_ = nullptr; }
    if (weatherStaging_) { SDL_ReleaseGPUTransferBuffer(device, weatherStaging_); weatherStaging_ = nullptr; }
    weatherStagingCap_ = 0;
    weatherAtlasW_ = 0;
    weatherAtlasH_ = 0;
    indexCount_ = 0;
    flatIndexCount_ = 0;
}

void GlobeRenderer::bakePlanet(SDL_GPUDevice* device, const derivean::planet::World& world) {
    if (!device) return;
    const derivean::planet::GlobeMeshData mesh = derivean::planet::buildGlobeMesh(world);
    uploadPlanetMesh(device, mesh);
}

void GlobeRenderer::uploadPlanetMesh(SDL_GPUDevice* device, const derivean::planet::GlobeMeshData& mesh) {
    if (!device) return;
    const size_t nVerts = mesh.elevations.size();
    if (nVerts == 0 || mesh.indices.empty()) return;

    std::vector<GlobeVertexGpu> verts(nVerts);
    for (size_t i = 0; i < nVerts; ++i) {
        auto& v = verts[i];
        const float px = mesh.positions[i * 3 + 0];
        const float py = mesh.positions[i * 3 + 1];
        const float pz = mesh.positions[i * 3 + 2];
        v.posElev = glm::vec4(px, py, pz, mesh.elevations[i]);
        v.normWater = glm::vec4(mesh.normals[i * 3 + 0], mesh.normals[i * 3 + 1], mesh.normals[i * 3 + 2], mesh.waterLevel[i]);
        v.colCrust = glm::vec4(mesh.colors[i * 3 + 0], mesh.colors[i * 3 + 1], mesh.colors[i * 3 + 2], mesh.crust[i]);
        v.diag = glm::vec4(mesh.diagnostics[i * 4 + 0], mesh.diagnostics[i * 4 + 1], mesh.diagnostics[i * 4 + 2], mesh.diagnostics[i * 4 + 3]);
        v.deformation = glm::vec4(mesh.tectonics[i * 3 + 0], mesh.tectonics[i * 3 + 1], mesh.tectonics[i * 3 + 2], mesh.meltShare[i]);
        if (mesh.oceanFlow.size() >= (i + 1) * 4) {
            v.oceanFlow = glm::vec4(mesh.oceanFlow[i * 4 + 0], mesh.oceanFlow[i * 4 + 1], mesh.oceanFlow[i * 4 + 2], mesh.oceanFlow[i * 4 + 3]);
        }
        v.mapMeta = glm::vec4(std::atan2(py, px), std::asin(std::clamp(pz, -1.0f, 1.0f)), 0.0f, 0.0f);
    }

    // Build antimeridian-split & pole-unwrapped flat equirectangular mesh (~0.3% extra vertices at ±180° seam).
    std::vector<GlobeVertexGpu> flatVerts = verts;
    std::vector<uint32_t> flatIndices;
    flatIndices.reserve(mesh.indices.size() + mesh.indices.size() / 64);
    auto emitFlatTri = [&](uint32_t i0, uint32_t i1, uint32_t i2) {
        uint32_t tri[3] = {i0, i1, i2};
        const float l0 = flatVerts[tri[0]].mapMeta.x;
        const float l1 = flatVerts[tri[1]].mapMeta.x;
        const float l2 = flatVerts[tri[2]].mapMeta.x;
        const float span = std::max({l0, l1, l2}) - std::min({l0, l1, l2});
        if (span <= kPi) {
            flatIndices.push_back(tri[0]);
            flatIndices.push_back(tri[1]);
            flatIndices.push_back(tri[2]);
            return;
        }
        // Emit seam-crossing triangle on both +180° and -180° sides; fragment shader clips exact [-pi, pi].
        uint32_t rightTri[3] = {tri[0], tri[1], tri[2]};
        uint32_t leftTri[3] = {tri[0], tri[1], tri[2]};
        for (int k = 0; k < 3; ++k) {
            if (flatVerts[tri[k]].mapMeta.x < 0.0f) {
                GlobeVertexGpu dup = flatVerts[tri[k]];
                dup.mapMeta.x += kTwoPi;
                rightTri[k] = uint32_t(flatVerts.size());
                flatVerts.push_back(dup);
            } else {
                GlobeVertexGpu dup = flatVerts[tri[k]];
                dup.mapMeta.x -= kTwoPi;
                leftTri[k] = uint32_t(flatVerts.size());
                flatVerts.push_back(dup);
            }
        }
        flatIndices.insert(flatIndices.end(), {rightTri[0], rightTri[1], rightTri[2],
                                               leftTri[0], leftTri[1], leftTri[2]});
    };
    for (size_t t = 0; t + 2 < mesh.indices.size(); t += 3) {
        const uint32_t tri[3] = {mesh.indices[t + 0], mesh.indices[t + 1], mesh.indices[t + 2]};
        int poleIdx = -1;
        for (int k = 0; k < 3; ++k) {
            if (std::abs(flatVerts[tri[k]].posElev.z) > 0.999995f) { poleIdx = k; break; }
        }
        if (poleIdx >= 0) {
            // Expand each polar fan triangle into a full [lonA, lonB] quad at lat = ±90° so the pole strip has zero notches.
            const uint32_t idxA = tri[(poleIdx + 1) % 3];
            const uint32_t idxB = tri[(poleIdx + 2) % 3];
            const float poleLat = std::copysign(kPi * 0.5f, flatVerts[tri[poleIdx]].posElev.z);
            GlobeVertexGpu poleA = flatVerts[tri[poleIdx]];
            poleA.mapMeta.x = flatVerts[idxA].mapMeta.x;
            poleA.mapMeta.y = poleLat;
            const uint32_t pA = uint32_t(flatVerts.size());
            flatVerts.push_back(poleA);
            GlobeVertexGpu poleB = flatVerts[tri[poleIdx]];
            poleB.mapMeta.x = flatVerts[idxB].mapMeta.x;
            poleB.mapMeta.y = poleLat;
            const uint32_t pB = uint32_t(flatVerts.size());
            flatVerts.push_back(poleB);
            emitFlatTri(pA, idxA, idxB);
            emitFlatTri(pA, idxB, pB);
        } else {
            emitFlatTri(tri[0], tri[1], tri[2]);
        }
    }

    SDL_GPUBuffer* vb = createBufferWithData(device, SDL_GPU_BUFFERUSAGE_VERTEX, verts.data(),
                                             uint32_t(verts.size() * sizeof(GlobeVertexGpu)));
    SDL_GPUBuffer* ib = createBufferWithData(device, SDL_GPU_BUFFERUSAGE_INDEX, mesh.indices.data(),
                                             uint32_t(mesh.indices.size() * sizeof(uint32_t)));
    SDL_GPUBuffer* fvb = createBufferWithData(device, SDL_GPU_BUFFERUSAGE_VERTEX, flatVerts.data(),
                                              uint32_t(flatVerts.size() * sizeof(GlobeVertexGpu)));
    SDL_GPUBuffer* fib = createBufferWithData(device, SDL_GPU_BUFFERUSAGE_INDEX, flatIndices.data(),
                                              uint32_t(flatIndices.size() * sizeof(uint32_t)));
    if (vb && ib && fvb && fib) {
        if (vertexBuf_) SDL_ReleaseGPUBuffer(device, vertexBuf_);
        if (indexBuf_) SDL_ReleaseGPUBuffer(device, indexBuf_);
        if (flatVertexBuf_) SDL_ReleaseGPUBuffer(device, flatVertexBuf_);
        if (flatIndexBuf_) SDL_ReleaseGPUBuffer(device, flatIndexBuf_);
        vertexBuf_ = vb;
        indexBuf_ = ib;
        indexCount_ = uint32_t(mesh.indices.size());
        flatVertexBuf_ = fvb;
        flatIndexBuf_ = fib;
        flatIndexCount_ = uint32_t(flatIndices.size());
        planetRadius_ = float(mesh.radius);
        seaLevel_ = float(mesh.seaLevel);
        const float hot = std::clamp((float(mesh.surfaceKelvin) - 900.0f) / 800.0f, 0.0f, 1.0f);
        thermalGlow_ = hot * hot * (3.0f - 2.0f * hot);
    } else {
        if (vb) SDL_ReleaseGPUBuffer(device, vb);
        if (ib) SDL_ReleaseGPUBuffer(device, ib);
        if (fvb) SDL_ReleaseGPUBuffer(device, fvb);
        if (fib) SDL_ReleaseGPUBuffer(device, fib);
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

glm::vec2 GlobeRenderer::flatMapScale(float aspect, const GlobeView& view) {
    const float effAspect = std::max(aspect, 0.25f);
    const float zoom = std::clamp(view.flatZoom, 1.0f, 8.0f);
    const float baseHalfH = std::min(0.80f, 0.90f * effAspect * 0.5f);
    const float scaleY = baseHalfH * zoom;
    const float scaleX = scaleY * 2.0f / effAspect;
    return {scaleX, scaleY};
}

std::optional<derivean::geometry::Vec3> GlobeRenderer::raycast(float normX, float normY, float aspect, const GlobeView& view) {
    const float ndcX = normX * 2.0f - 1.0f;
    const float ndcY = 1.0f - normY * 2.0f;
    if (view.flatMap) {
        const glm::vec2 scale = flatMapScale(aspect, view);
        const float relLon = (ndcX / scale.x) * kPi;
        const float lat = (ndcY / scale.y) * (kPi * 0.5f) + view.flatCenterLat;
        if (std::abs(relLon) > kPi || std::abs(lat) > kPi * 0.5f) return std::nullopt;
        const double lon = double(wrapPi(relLon + view.flatCenterLon));
        const double dLat = double(lat);
        const double cl = std::cos(dLat);
        return derivean::geometry::Vec3{cl * std::cos(lon), cl * std::sin(lon), std::sin(dLat)};
    }
    glm::vec3 ro, right, up, fwd;
    globeBasis(view, ro, right, up, fwd);
    const glm::vec3 rd = glm::normalize(fwd + right * (ndcX * aspect * kTanHalfFov) + up * (ndcY * kTanHalfFov));

    const float b = glm::dot(ro, rd);
    const float c = glm::dot(ro, ro) - 1.0f;
    const float disc = b * b - c;
    if (disc < 0.0f) return std::nullopt;
    const float t = -b - std::sqrt(disc);
    if (t <= 0.0f) return std::nullopt;
    const glm::vec3 hit = glm::normalize(ro + rd * t);
    return derivean::geometry::Vec3{double(hit.x), double(hit.y), double(hit.z)};
}

GlobeScreenPin GlobeRenderer::project(const derivean::geometry::Vec3& unitEcef, float aspect, const GlobeView& view) {
    if (!std::isfinite(aspect)) return {};
    glm::vec3 p(float(unitEcef.x), float(unitEcef.y), float(unitEcef.z));
    const float plen = glm::length(p);
    if (!(plen >= 1e-5f)) return {};
    p /= plen;

    if (view.flatMap) {
        const float lon = std::atan2(p.y, p.x);
        const float lat = std::asin(std::clamp(p.z, -1.0f, 1.0f));
        const float relLon = wrapPi(lon - view.flatCenterLon);
        const glm::vec2 scale = flatMapScale(aspect, view);
        const float ndcX = (relLon / kPi) * scale.x;
        const float ndcY = ((lat - view.flatCenterLat) / (kPi * 0.5f)) * scale.y;
        const float nx = ndcX * 0.5f + 0.5f;
        const float ny = 0.5f - ndcY * 0.5f;
        if (!(nx >= 0.01f && nx <= 0.99f && ny >= 0.01f && ny <= 0.99f)) return {};
        return {nx, ny, true};
    }

    glm::vec3 ro, right, up, fwd;
    globeBasis(view, ro, right, up, fwd);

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
    const glm::vec2 fScale = flatMapScale(aspect, view);
    gu.playerEcef = glm::vec4(playerEcef, showPlayerPin);
    gu.weatherParams.x = weatherTemperatureScale_;
    gu.flatParams = glm::vec4(view.flatMap ? 1.0f : 0.0f, wrapPi(view.flatCenterLon), view.flatCenterLat, 0.0f);
    gu.flatScale = glm::vec4(fScale.x, fScale.y, std::clamp(view.flatZoom, 1.0f, 8.0f), 0.0f);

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

    // 1. Space backdrop (8K NASA Gaia Milky Way + orbital limb halo or flat map frame).
    SDL_BindGPUGraphicsPipeline(pass, backdropPipeline_);
    SDL_PushGPUFragmentUniformData(cmd, 0, &gu, sizeof(gu));
    SDL_GPUTextureSamplerBinding mwBind{sharedMilkyWay ? sharedMilkyWay : weatherAtlas_, gpu.linearWrap()};
    SDL_BindGPUFragmentSamplers(pass, 0, &mwBind, 1);
    SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);

    // 2. Planet surface mesh (3D relief-displaced globe OR 2:1 seam-split flat equirectangular strip map).
    if (view.flatMap && flatVertexBuf_ && flatIndexBuf_ && flatIndexCount_ > 0) {
        SDL_BindGPUGraphicsPipeline(pass, flatMeshPipeline_);
        SDL_GPUTextureSamplerBinding wxBind{weatherAtlas_, gpu.linearClamp()};
        SDL_BindGPUFragmentSamplers(pass, 0, &wxBind, 1);
        SDL_GPUBufferBinding vbind{flatVertexBuf_, 0};
        SDL_GPUBufferBinding ibind{flatIndexBuf_, 0};
        SDL_BindGPUVertexBuffers(pass, 0, &vbind, 1);
        SDL_BindGPUIndexBuffer(pass, &ibind, SDL_GPU_INDEXELEMENTSIZE_32BIT);
        const bool centered = std::abs(gu.flatParams.y) < 1e-4f;
        const float shifts[3] = {-kTwoPi, 0.0f, kTwoPi};
        const int begin = centered ? 1 : 0;
        const int end = centered ? 2 : 3;
        for (int s = begin; s < end; ++s) {
            gu.flatParams.w = shifts[s];
            SDL_PushGPUVertexUniformData(cmd, 0, &gu, sizeof(gu));
            SDL_PushGPUFragmentUniformData(cmd, 0, &gu, sizeof(gu));
            SDL_DrawGPUIndexedPrimitives(pass, flatIndexCount_, 1, 0, 0, 0);
        }
    } else if (!view.flatMap && vertexBuf_ && indexBuf_ && indexCount_ > 0) {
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
