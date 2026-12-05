// Cohesive 1:1 3D orbital globe & 2:1 flat equirectangular map renderer (699 lines).
#include "map/service/GlobeRenderer.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "planet/fn/GlobeMesh.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include <glm/gtc/matrix_transform.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <mutex>
#include <vector>

namespace derivean::render {
namespace {

constexpr float kTanHalfFov = GlobeRenderer::kTanHalfFov;
constexpr float kPi = 3.14159265358979323846f;
constexpr float kTwoPi = 6.28318530717958647692f;

float wrapPi(float angle) {
    return std::remainder(angle, kTwoPi);
}

inline uint32_t align16(uint32_t v) {
    return (v + 15u) & ~15u;
}

bool ensureGpuBuffer(SDL_GPUDevice* device, SDL_GPUBufferUsageFlags usage,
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

struct alignas(16) GlobeShockUniforms {
    glm::vec4 header{}; // x = count (0..12), y = elapsedSec, z = showPulses (0/1), w = 0
    glm::vec4 posKind[GlobeRenderer::kMaxShockMarkers]{};   // xyz = unitDir, w = ShockKind
    glm::vec4 radiusAge[GlobeRenderer::kMaxShockMarkers]{}; // x = angRad, y = phase, z = strength, w = recency
};

std::mutex gShockMutex;
std::array<GlobeShockMarker, GlobeRenderer::kMaxShockMarkers> gShockMarkers{};
size_t gShockCount{0};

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

    // 1. Space backdrop pipeline (8K Gaia Milky Way + atmospheric limb halo).
    // Uses reversed-Z EQUAL at z = 0.0 so drawing the opaque 3D globe first early-Z rejects occluded space pixels.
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
    bp.depth_stencil_state.enable_depth_test = true;
    bp.depth_stencil_state.enable_depth_write = false;
    bp.depth_stencil_state.compare_op = SDL_GPU_COMPAREOP_EQUAL;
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
    SDL_GPUShader* mFs = loadEmbeddedShader(dev, {"shader/map/GlobeMesh.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 1, 0, 0, 2});
    if (!mVs || !mFs) {
        if (mVs) SDL_ReleaseGPUShader(dev, mVs);
        if (mFs) SDL_ReleaseGPUShader(dev, mFs);
        return false;
    }

    SDL_GPUVertexBufferDescription vbufDesc{};
    vbufDesc.slot = 0;
    vbufDesc.pitch = sizeof(VertexGpu);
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

void GlobeRenderer::setDeepTimeShocks(std::span<const GlobeShockMarker> shocks) {
    std::lock_guard<std::mutex> lock(gShockMutex);
    const size_t n = std::min(shocks.size(), kMaxShockMarkers);
    gShockCount = n;
    for (size_t i = 0; i < n; ++i) {
        GlobeShockMarker m = shocks[i];
        const double len = std::sqrt(m.unitDir.x * m.unitDir.x + m.unitDir.y * m.unitDir.y + m.unitDir.z * m.unitDir.z);
        if (len > 1e-12) {
            m.unitDir.x /= len;
            m.unitDir.y /= len;
            m.unitDir.z /= len;
        } else {
            m.unitDir = {0.0, 0.0, 1.0};
        }
        gShockMarkers[i] = m;
    }
}

void GlobeRenderer::reset(SDL_GPUDevice* device) {
    {
        std::lock_guard<std::mutex> lock(gShockMutex);
        gShockCount = 0;
    }
    hasWeather_ = false;
    lastWeatherPtr_ = nullptr;
    lastWeatherRevision_ = 0;
    if (device) {
        if (vertexBuf_) { SDL_ReleaseGPUBuffer(device, vertexBuf_); vertexBuf_ = nullptr; }
        if (indexBuf_) { SDL_ReleaseGPUBuffer(device, indexBuf_); indexBuf_ = nullptr; }
        if (flatVertexBuf_) { SDL_ReleaseGPUBuffer(device, flatVertexBuf_); flatVertexBuf_ = nullptr; }
        if (flatIndexBuf_) { SDL_ReleaseGPUBuffer(device, flatIndexBuf_); flatIndexBuf_ = nullptr; }
        if (meshStaging_) { SDL_ReleaseGPUTransferBuffer(device, meshStaging_); meshStaging_ = nullptr; }
    }
    vertexBufCap_ = 0;
    indexBufCap_ = 0;
    flatVertexBufCap_ = 0;
    flatIndexBufCap_ = 0;
    meshStagingCap_ = 0;
    indexCount_ = 0;
    flatIndexCount_ = 0;
    stagedVertCount_ = 0;
    stagedIndexCount_ = 0;
    cachedTopoVerts_ = 0;
    cachedTopoIndices_ = 0;
    vertsDirty_ = false;
    indicesDirty_ = false;
    flatTopoBuilt_ = false;
    flatVertsDirty_ = false;
    flatIndicesDirty_ = false;
    cpuVerts_.clear();
    cpuIndices_.clear();
    cachedLonLat_.clear();
    flatDups_.clear();
    flatIndicesCache_.clear();
    cpuFlatVerts_.clear();
}

void GlobeRenderer::destroy(SDL_GPUDevice* device) {
    if (!device) return;
    if (backdropPipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, backdropPipeline_); backdropPipeline_ = nullptr; }
    if (meshPipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, meshPipeline_); meshPipeline_ = nullptr; }
    if (flatMeshPipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, flatMeshPipeline_); flatMeshPipeline_ = nullptr; }
    reset(device);
    if (weatherAtlas_) { SDL_ReleaseGPUTexture(device, weatherAtlas_); weatherAtlas_ = nullptr; }
    if (weatherStaging_) { SDL_ReleaseGPUTransferBuffer(device, weatherStaging_); weatherStaging_ = nullptr; }
    weatherStagingCap_ = 0;
    weatherAtlasW_ = 0;
    weatherAtlasH_ = 0;
}

void GlobeRenderer::bakePlanet(SDL_GPUDevice* device, const derivean::planet::World& world) {
    if (!device) return;
    const derivean::planet::GlobeMeshData mesh = derivean::planet::buildGlobeMesh(world);
    uploadPlanetMesh(device, mesh);
}

void GlobeRenderer::buildFlatTopology() {
    const uint32_t baseCount = uint32_t(cpuVerts_.size());
    flatDups_.clear();
    flatIndicesCache_.clear();
    flatIndicesCache_.reserve(cpuIndices_.size() + cpuIndices_.size() / 64);

    // Track lon/lat for base vertices + any appended seam/pole duplicates without copying 112B structs.
    std::vector<glm::vec2> lonLat = cachedLonLat_;
    lonLat.reserve(baseCount + baseCount / 64);

    auto addDup = [&](uint32_t srcIdx, float lon, float lat) -> uint32_t {
        const uint32_t outIdx = baseCount + uint32_t(flatDups_.size());
        flatDups_.push_back({srcIdx, lon, lat});
        lonLat.emplace_back(lon, lat);
        return outIdx;
    };

    auto emitFlatTri = [&](uint32_t i0, uint32_t i1, uint32_t i2) {
        const uint32_t tri[3] = {i0, i1, i2};
        const float l0 = lonLat[tri[0]].x;
        const float l1 = lonLat[tri[1]].x;
        const float l2 = lonLat[tri[2]].x;
        const float span = std::max({l0, l1, l2}) - std::min({l0, l1, l2});
        if (span <= kPi) {
            flatIndicesCache_.push_back(tri[0]);
            flatIndicesCache_.push_back(tri[1]);
            flatIndicesCache_.push_back(tri[2]);
            return;
        }
        // Emit seam-crossing triangle on both +180° and -180° sides; fragment shader clips exact [-pi, pi].
        uint32_t rightTri[3] = {tri[0], tri[1], tri[2]};
        uint32_t leftTri[3] = {tri[0], tri[1], tri[2]};
        for (int k = 0; k < 3; ++k) {
            const uint32_t vIdx = tri[k];
            const uint32_t rootSrc = vIdx < baseCount ? vIdx : flatDups_[vIdx - baseCount].srcIdx;
            const glm::vec2 ll = lonLat[vIdx];
            if (ll.x < 0.0f) {
                rightTri[k] = addDup(rootSrc, ll.x + kTwoPi, ll.y);
            } else {
                leftTri[k] = addDup(rootSrc, ll.x - kTwoPi, ll.y);
            }
        }
        flatIndicesCache_.insert(flatIndicesCache_.end(), {rightTri[0], rightTri[1], rightTri[2],
                                                           leftTri[0], leftTri[1], leftTri[2]});
    };

    for (size_t t = 0; t + 2 < cpuIndices_.size(); t += 3) {
        const uint32_t tri[3] = {cpuIndices_[t + 0], cpuIndices_[t + 1], cpuIndices_[t + 2]};
        int poleIdx = -1;
        for (int k = 0; k < 3; ++k) {
            if (std::abs(cpuVerts_[tri[k]].posElev.z) > 0.999995f) { poleIdx = k; break; }
        }
        if (poleIdx >= 0) {
            // Expand each polar fan triangle into a full [lonA, lonB] quad at lat = ±90° so the pole strip has zero notches.
            const uint32_t poleSrc = tri[poleIdx];
            const uint32_t idxA = tri[(poleIdx + 1) % 3];
            const uint32_t idxB = tri[(poleIdx + 2) % 3];
            const float poleLat = std::copysign(kPi * 0.5f, cpuVerts_[poleSrc].posElev.z);
            const uint32_t pA = addDup(poleSrc, lonLat[idxA].x, poleLat);
            const uint32_t pB = addDup(poleSrc, lonLat[idxB].x, poleLat);
            emitFlatTri(pA, idxA, idxB);
            emitFlatTri(pA, idxB, pB);
        } else {
            emitFlatTri(tri[0], tri[1], tri[2]);
        }
    }

    flatTopoBuilt_ = true;
    flatIndicesDirty_ = true;
    flatVertsDirty_ = true;
}

void GlobeRenderer::uploadPlanetMesh(SDL_GPUDevice* device, const derivean::planet::GlobeMeshData& mesh) {
    if (!device) return;
    const size_t nVerts = mesh.elevations.size();
    if (nVerts == 0 || mesh.indices.empty()) return;

    const bool topoChanged = (nVerts != cachedTopoVerts_ || mesh.indices.size() != cachedTopoIndices_
                              || cachedLonLat_.size() != nVerts);
    if (topoChanged) {
        cachedLonLat_.resize(nVerts);
        const float* pos = mesh.positions.data();
        for (size_t i = 0; i < nVerts; ++i) {
            const float px = pos[i * 3 + 0];
            const float py = pos[i * 3 + 1];
            const float pz = pos[i * 3 + 2];
            cachedLonLat_[i] = glm::vec2(std::atan2(py, px), std::asin(std::clamp(pz, -1.0f, 1.0f)));
        }
        cpuIndices_ = mesh.indices;
        cachedTopoVerts_ = uint32_t(nVerts);
        cachedTopoIndices_ = uint32_t(mesh.indices.size());
        indicesDirty_ = true;
        flatTopoBuilt_ = false;
        flatIndicesDirty_ = true;
    }

    cpuVerts_.resize(nVerts);
    const float* pos = mesh.positions.data();
    const float* elev = mesh.elevations.data();
    const float* norm = mesh.normals.data();
    const float* water = mesh.waterLevel.data();
    const float* col = mesh.colors.data();
    const float* crust = mesh.crust.data();
    const float* diag = mesh.diagnostics.data();
    const float* tect = mesh.tectonics.data();
    const float* melt = mesh.meltShare.data();
    const bool hasFlow = mesh.oceanFlow.size() >= nVerts * 4;
    const float* flow = hasFlow ? mesh.oceanFlow.data() : nullptr;
    const glm::vec2* lonLat = cachedLonLat_.data();

    for (size_t i = 0; i < nVerts; ++i) {
        auto& v = cpuVerts_[i];
        const size_t i3 = i * 3;
        const size_t i4 = i * 4;
        v.posElev = glm::vec4(pos[i3 + 0], pos[i3 + 1], pos[i3 + 2], elev[i]);
        v.normWater = glm::vec4(norm[i3 + 0], norm[i3 + 1], norm[i3 + 2], water[i]);
        v.colCrust = glm::vec4(col[i3 + 0], col[i3 + 1], col[i3 + 2], crust[i]);
        v.diag = glm::vec4(diag[i4 + 0], diag[i4 + 1], diag[i4 + 2], diag[i4 + 3]);
        v.deformation = glm::vec4(tect[i3 + 0], tect[i3 + 1], tect[i3 + 2], melt[i]);
        v.oceanFlow = hasFlow
            ? glm::vec4(flow[i4 + 0], flow[i4 + 1], flow[i4 + 2], flow[i4 + 3])
            : glm::vec4(0.0f);
        v.mapMeta = glm::vec4(lonLat[i].x, lonLat[i].y, 0.0f, 0.0f);
    }

    stagedVertCount_ = uint32_t(nVerts);
    stagedIndexCount_ = uint32_t(mesh.indices.size());
    vertsDirty_ = true;
    flatVertsDirty_ = true;

    planetRadius_ = float(mesh.radius);
    seaLevel_ = float(mesh.seaLevel);
    const float hot = std::clamp((float(mesh.surfaceKelvin) - 900.0f) / 800.0f, 0.0f, 1.0f);
    thermalGlow_ = hot * hot * (3.0f - 2.0f * hot);
}

bool GlobeRenderer::needsMeshSync(bool flatMap) const noexcept {
    if (cpuVerts_.empty() || cpuIndices_.empty()) return false;
    if (vertsDirty_ || indicesDirty_) return true;
    if (flatMap && (!flatTopoBuilt_ || flatVertsDirty_ || flatIndicesDirty_)) return true;
    return false;
}

void GlobeRenderer::syncMesh(SDL_GPUDevice* device, SDL_GPUCopyPass* copy, bool flatMap) {
    if (!device || !copy || !needsMeshSync(flatMap)) return;

    if (flatMap && !flatTopoBuilt_) {
        buildFlatTopology();
    }

    const bool doVerts = vertsDirty_;
    const bool doIndices = indicesDirty_;
    const bool doFlatVerts = flatMap && flatVertsDirty_;
    const bool doFlatIndices = flatMap && flatIndicesDirty_;

    if (doFlatVerts) {
        const size_t baseN = cpuVerts_.size();
        cpuFlatVerts_.resize(baseN + flatDups_.size());
        std::memcpy(cpuFlatVerts_.data(), cpuVerts_.data(), baseN * sizeof(VertexGpu));
        for (size_t k = 0; k < flatDups_.size(); ++k) {
            const FlatDup& d = flatDups_[k];
            VertexGpu v = cpuVerts_[d.srcIdx];
            v.mapMeta.x = d.lon;
            v.mapMeta.y = d.lat;
            cpuFlatVerts_[baseN + k] = v;
        }
    }

    const uint32_t vbBytes = doVerts ? uint32_t(cpuVerts_.size() * sizeof(VertexGpu)) : 0u;
    const uint32_t ibBytes = doIndices ? uint32_t(cpuIndices_.size() * sizeof(uint32_t)) : 0u;
    const uint32_t fvbBytes = doFlatVerts ? uint32_t(cpuFlatVerts_.size() * sizeof(VertexGpu)) : 0u;
    const uint32_t fibBytes = doFlatIndices ? uint32_t(flatIndicesCache_.size() * sizeof(uint32_t)) : 0u;

    if (vbBytes && !ensureGpuBuffer(device, SDL_GPU_BUFFERUSAGE_VERTEX, vertexBuf_, vertexBufCap_, vbBytes)) return;
    if (ibBytes && !ensureGpuBuffer(device, SDL_GPU_BUFFERUSAGE_INDEX, indexBuf_, indexBufCap_, ibBytes)) return;
    if (fvbBytes && !ensureGpuBuffer(device, SDL_GPU_BUFFERUSAGE_VERTEX, flatVertexBuf_, flatVertexBufCap_, fvbBytes)) return;
    if (fibBytes && !ensureGpuBuffer(device, SDL_GPU_BUFFERUSAGE_INDEX, flatIndexBuf_, flatIndexBufCap_, fibBytes)) return;

    uint32_t vbOff = 0, ibOff = 0, fvbOff = 0, fibOff = 0, totalBytes = 0;
    if (vbBytes)  { vbOff = totalBytes;  totalBytes = align16(totalBytes + vbBytes); }
    if (ibBytes)  { ibOff = totalBytes;  totalBytes = align16(totalBytes + ibBytes); }
    if (fvbBytes) { fvbOff = totalBytes; totalBytes = align16(totalBytes + fvbBytes); }
    if (fibBytes) { fibOff = totalBytes; totalBytes = align16(totalBytes + fibBytes); }
    if (totalBytes == 0) return;

    if (!meshStaging_ || meshStagingCap_ < totalBytes) {
        if (meshStaging_) SDL_ReleaseGPUTransferBuffer(device, meshStaging_);
        SDL_GPUTransferBufferCreateInfo tbinfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, totalBytes, 0};
        meshStaging_ = SDL_CreateGPUTransferBuffer(device, &tbinfo);
        meshStagingCap_ = meshStaging_ ? totalBytes : 0u;
        if (!meshStaging_) return;
    }

    auto* dst = static_cast<uint8_t*>(SDL_MapGPUTransferBuffer(device, meshStaging_, true));
    if (!dst) return;
    if (vbBytes)  std::memcpy(dst + vbOff, cpuVerts_.data(), vbBytes);
    if (ibBytes)  std::memcpy(dst + ibOff, cpuIndices_.data(), ibBytes);
    if (fvbBytes) std::memcpy(dst + fvbOff, cpuFlatVerts_.data(), fvbBytes);
    if (fibBytes) std::memcpy(dst + fibOff, flatIndicesCache_.data(), fibBytes);
    SDL_UnmapGPUTransferBuffer(device, meshStaging_);

    auto copyBuf = [&](SDL_GPUBuffer* target, uint32_t off, uint32_t sz) {
        SDL_GPUTransferBufferLocation src{meshStaging_, off};
        SDL_GPUBufferRegion region{target, 0, sz};
        SDL_UploadToGPUBuffer(copy, &src, &region, true);
    };
    if (vbBytes)  { copyBuf(vertexBuf_, vbOff, vbBytes); vertsDirty_ = false; }
    if (ibBytes)  { copyBuf(indexBuf_, ibOff, ibBytes); indexCount_ = uint32_t(cpuIndices_.size()); indicesDirty_ = false; }
    if (fvbBytes) { copyBuf(flatVertexBuf_, fvbOff, fvbBytes); flatVertsDirty_ = false; }
    if (fibBytes) { copyBuf(flatIndexBuf_, fibOff, fibBytes); flatIndexCount_ = uint32_t(flatIndicesCache_.size()); flatIndicesDirty_ = false; }
}

bool GlobeRenderer::needsWeatherSync(const derivean::GlobalWeatherMap& wx) const noexcept {
    if (wx.width <= 0 || wx.height <= 0 || wx.data.size() < size_t(wx.width) * size_t(wx.height) * 4u) return false;
    if (!hasWeather_ || !weatherAtlas_) return true;
    if (wx.revision != 0 && wx.revision == lastWeatherRevision_) return false;
    if (wx.revision == 0 && lastWeatherRevision_ == 0 && lastWeatherPtr_ == wx.data.data()
        && weatherAtlasW_ == uint32_t(wx.width) && weatherAtlasH_ == uint32_t(wx.height)) return false;
    return true;
}

void GlobeRenderer::syncWeather(SDL_GPUDevice* device, SDL_GPUCopyPass* copy, const derivean::GlobalWeatherMap& wx) {
    if (!device || !needsWeatherSync(wx)) return;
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
            lastWeatherPtr_ = wx.data.data();
            lastWeatherRevision_ = wx.revision;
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
        lastWeatherPtr_ = wx.data.data();
        lastWeatherRevision_ = wx.revision;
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

    GlobeShockUniforms shockU{};
    {
        std::lock_guard<std::mutex> lock(gShockMutex);
        const bool showPulses = gShockCount > 0 && (!frame || view.showWeatherPins);
        shockU.header = glm::vec4(float(gShockCount), elapsedSec, showPulses ? 1.0f : 0.0f, 0.0f);
        for (size_t i = 0; i < gShockCount; ++i) {
            const auto& m = gShockMarkers[i];
            shockU.posKind[i] = glm::vec4(float(m.unitDir.x), float(m.unitDir.y), float(m.unitDir.z), float(m.kind));
            shockU.radiusAge[i] = glm::vec4(m.angularRadiusRad, m.phaseOffset, m.strength, m.recency);
        }
    }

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

    auto drawBackdrop = [&]() {
        SDL_BindGPUGraphicsPipeline(pass, backdropPipeline_);
        SDL_PushGPUFragmentUniformData(cmd, 0, &gu, sizeof(gu));
        SDL_GPUTextureSamplerBinding mwBind{sharedMilkyWay ? sharedMilkyWay : weatherAtlas_, gpu.linearWrap()};
        SDL_BindGPUFragmentSamplers(pass, 0, &mwBind, 1);
        SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);
    };

    if (view.flatMap) {
        // Flat map writes no depth, so draw backdrop at z = 0.0 first, then the flat strip map on top.
        drawBackdrop();
        if (flatVertexBuf_ && flatIndexBuf_ && flatIndexCount_ > 0) {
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
                SDL_PushGPUFragmentUniformData(cmd, 1, &shockU, sizeof(shockU));
                SDL_DrawGPUIndexedPrimitives(pass, flatIndexCount_, 1, 0, 0, 0);
            }
        }
    } else {
        // 3D globe writes reversed-Z > 0 first so the 8K Milky Way backdrop early-Z rejects occluded pixels.
        if (vertexBuf_ && indexBuf_ && indexCount_ > 0) {
            SDL_BindGPUGraphicsPipeline(pass, meshPipeline_);
            SDL_PushGPUVertexUniformData(cmd, 0, &gu, sizeof(gu));
            SDL_PushGPUFragmentUniformData(cmd, 0, &gu, sizeof(gu));
            SDL_PushGPUFragmentUniformData(cmd, 1, &shockU, sizeof(shockU));
            SDL_GPUTextureSamplerBinding wxBind{weatherAtlas_, gpu.linearClamp()};
            SDL_BindGPUFragmentSamplers(pass, 0, &wxBind, 1);
            SDL_GPUBufferBinding vbind{vertexBuf_, 0};
            SDL_GPUBufferBinding ibind{indexBuf_, 0};
            SDL_BindGPUVertexBuffers(pass, 0, &vbind, 1);
            SDL_BindGPUIndexBuffer(pass, &ibind, SDL_GPU_INDEXELEMENTSIZE_32BIT);
            SDL_DrawGPUIndexedPrimitives(pass, indexCount_, 1, 0, 0, 0);
        }
        drawBackdrop();
    }

    SDL_EndGPURenderPass(pass);
}

} // namespace derivean::render
