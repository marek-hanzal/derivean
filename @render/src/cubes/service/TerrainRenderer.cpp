// Cohesive 15-level packed voxel & far-cube terrain, watertight LOD seam, 4-cascade curved sun shadow, and nested SWE/ocean water renderer (827 lines).
#include "cubes/service/TerrainRenderer.hpp"
#include "horizon/type/CubeChunk.hpp"
#include "voxel/constant/Materials.hpp"

#include <glm/gtc/matrix_transform.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>

namespace derivean::render {
namespace {

uint64_t packCellKey(derivean::Cell c) {
    constexpr uint64_t m = (1ULL << 21) - 1ULL;
    return (uint64_t(c.x) & m) | ((uint64_t(c.y) & m) << 21) | ((uint64_t(c.z) & m) << 42);
}

float srgbToLinear(float c) {
    return c <= 0.04045f ? c / 12.92f : std::pow((c + 0.055f) / 1.055f, 2.4f);
}

glm::mat4 buildOrthoLightMatrix(const glm::vec3& eye, const std::array<double, 3>& renderOrigin,
                                const glm::vec3& sunDir, float halfExtent, uint32_t texSize) {
    // Clamp grazing light slope so ortho shadows stay active down to discGate (-0.016) without infinite elongation.
    const glm::vec3 dir = glm::normalize(glm::vec3(sunDir.x, std::max(sunDir.y, 0.04f), sunDir.z));
    // Smoothly transition up basis near zenith (58..72 deg) instead of a 90-degree snap at |y| == 0.96.
    const float tUp = std::clamp((std::abs(dir.y) - 0.85f) / 0.10f, 0.0f, 1.0f);
    const float sUp = tUp * tUp * (3.0f - 2.0f * tUp);
    const glm::vec3 up = glm::normalize(glm::vec3(0.0f, 1.0f - sUp, sUp));
    const glm::mat4 lightView = glm::lookAt(eye + dir * (halfExtent * 2.5f + 400.0f), eye, up);

    // Snap world origin (0,0,0) in double precision to the shadow texel grid so 64 m renderOrigin shifts never jump cascades.
    const double texelWorld = (2.0 * double(halfExtent)) / double(texSize);
    const glm::dvec3 worldOriginInRender(-renderOrigin[0], -renderOrigin[1], -renderOrigin[2]);
    const double lsX = double(lightView[0][0]) * worldOriginInRender.x
                     + double(lightView[1][0]) * worldOriginInRender.y
                     + double(lightView[2][0]) * worldOriginInRender.z
                     + double(lightView[3][0]);
    const double lsY = double(lightView[0][1]) * worldOriginInRender.x
                     + double(lightView[1][1]) * worldOriginInRender.y
                     + double(lightView[2][1]) * worldOriginInRender.z
                     + double(lightView[3][1]);
    const double snapX = std::floor(lsX / texelWorld) * texelWorld - lsX;
    const double snapY = std::floor(lsY / texelWorld) * texelWorld - lsY;

    const float zNear = 1.0f;
    const float zFar = halfExtent * 5.0f + 1200.0f;
    glm::mat4 proj = glm::orthoRH_ZO(-halfExtent, halfExtent, -halfExtent, halfExtent, zNear, zFar);
    proj[3][0] += float(snapX / double(halfExtent));
    proj[3][1] += float(snapY / double(halfExtent));
    return proj * lightView;
}

} // namespace

bool TerrainRenderer::init(GpuContext& gpu) {
    SDL_GPUDevice* dev = gpu.device();

    // Populate material albedo palette directly from compile-time `derivean::Materials`.
    for (size_t i = 0; i < std::min<size_t>(derivean::Materials.size(), palette_.colors.size()); ++i) {
        const auto& mat = derivean::Materials[i];
        const float r = srgbToLinear(float((mat.color >> 16) & 0xFFu) / 255.0f);
        const float g = srgbToLinear(float((mat.color >> 8) & 0xFFu) / 255.0f);
        const float b = srgbToLinear(float(mat.color & 0xFFu) / 255.0f);
        const float loose = (mat.matter == derivean::Matter::Granular) ? 1.0f : 0.0f;
        palette_.colors[i] = glm::vec4(r, g, b, loose);
        if (mat.name == "Magma" || mat.name == "magma") {
            magmaId_ = float(i);
        }
    }

    // Initialize level 0 (0.125 m terrain voxels; 0.25 m x 0.125 m 1/16 voxel waves) + levels 1..14 far cubes.
    terrainBatches_[0].init(0, derivean::VoxelSize, derivean::VoxelSize);
    waterBatches_[0].init(0, derivean::VoxelWaveCellEdge, derivean::VoxelWaveYEdge);
    for (int lvl = 1; lvl < int(MaxCubeLevels); ++lvl) {
        const int clamped = std::min(lvl, derivean::CoarsestCubes);
        terrainBatches_[lvl].init(lvl, derivean::edgeOf(clamped), derivean::yEdgeOf(clamped));
        waterBatches_[lvl].init(lvl, derivean::edgeOf(clamped), derivean::yEdgeOf(clamped));
    }

    // 1. Opaque terrain pipeline (reversed-Z GREATER, back-face culled).
    SDL_GPUShader* cVs = loadEmbeddedShader(dev, {"shader/terrain/Cube.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 1, 1});
    SDL_GPUShader* cFs = loadEmbeddedShader(dev, {"shader/terrain/Cube.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 9, 0, 0, 4});
    if (!cVs || !cFs) {
        if (cVs) SDL_ReleaseGPUShader(dev, cVs);
        if (cFs) SDL_ReleaseGPUShader(dev, cFs);
        return false;
    }

    SDL_GPUColorTargetDescription hdrTarget{};
    hdrTarget.format = gpu.hdrFormat();

    SDL_GPUGraphicsPipelineCreateInfo cp{};
    cp.vertex_shader = cVs;
    cp.fragment_shader = cFs;
    cp.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    cp.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    cp.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_BACK;
    cp.rasterizer_state.front_face = SDL_GPU_FRONTFACE_COUNTER_CLOCKWISE;
    cp.depth_stencil_state.enable_depth_test = true;
    cp.depth_stencil_state.enable_depth_write = true;
    cp.depth_stencil_state.compare_op = SDL_GPU_COMPAREOP_GREATER;
    cp.target_info.color_target_descriptions = &hdrTarget;
    cp.target_info.num_color_targets = 1;
    cp.target_info.depth_stencil_format = gpu.depthFormat();
    cp.target_info.has_depth_stencil_target = true;

    cubePipeline_ = SDL_CreateGPUGraphicsPipeline(dev, &cp);
    SDL_ReleaseGPUShader(dev, cVs);
    SDL_ReleaseGPUShader(dev, cFs);
    if (!cubePipeline_) {
        std::fprintf(stderr, "[terrain] Failed to create cubePipeline: %s\n", SDL_GetError());
        return false;
    }

    // 2. Depth-only 4-cascade Sun shadow map pipeline (standard ortho LESS, two-sided with slope bias).
    SDL_GPUShader* sVs = loadEmbeddedShader(dev, {"shader/terrain/Shadow.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 1, 1});
    SDL_GPUShader* sFs = loadEmbeddedShader(dev, {"shader/terrain/Shadow.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 0, 0, 0, 0});
    if (!sVs || !sFs) {
        if (sVs) SDL_ReleaseGPUShader(dev, sVs);
        if (sFs) SDL_ReleaseGPUShader(dev, sFs);
        return false;
    }

    SDL_GPUGraphicsPipelineCreateInfo sp{};
    sp.vertex_shader = sVs;
    sp.fragment_shader = sFs;
    sp.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    sp.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    sp.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    sp.rasterizer_state.depth_bias_constant_factor = 1.5f;
    sp.rasterizer_state.depth_bias_slope_factor = 2.0f;
    sp.rasterizer_state.enable_depth_bias = true;
    sp.depth_stencil_state.enable_depth_test = true;
    sp.depth_stencil_state.enable_depth_write = true;
    sp.depth_stencil_state.compare_op = SDL_GPU_COMPAREOP_LESS;
    sp.target_info.num_color_targets = 0;
    sp.target_info.depth_stencil_format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    sp.target_info.has_depth_stencil_target = true;

    shadowPipeline_ = SDL_CreateGPUGraphicsPipeline(dev, &sp);
    SDL_ReleaseGPUShader(dev, sVs);
    SDL_ReleaseGPUShader(dev, sFs);
    if (!shadowPipeline_) {
        std::fprintf(stderr, "[terrain] Failed to create shadowPipeline: %s\n", SDL_GetError());
        return false;
    }

    // 3. Water pipeline (alpha-blended over HDR color, reversed-Z GREATER, depth write ON for Snell/underwater occlusion).
    SDL_GPUShader* wVs = loadEmbeddedShader(dev, {"shader/water/Water.vert", SDL_GPU_SHADERSTAGE_VERTEX, 1, 0, 1, 2});
    SDL_GPUShader* wFs = loadEmbeddedShader(dev, {"shader/water/Water.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 10, 0, 0, 4});
    if (!wVs || !wFs) {
        if (wVs) SDL_ReleaseGPUShader(dev, wVs);
        if (wFs) SDL_ReleaseGPUShader(dev, wFs);
        return false;
    }

    SDL_GPUColorTargetDescription waterTarget{};
    waterTarget.format = gpu.hdrFormat();
    waterTarget.blend_state.enable_blend = true;
    waterTarget.blend_state.src_color_blendfactor = SDL_GPU_BLENDFACTOR_SRC_ALPHA;
    waterTarget.blend_state.dst_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
    waterTarget.blend_state.color_blend_op = SDL_GPU_BLENDOP_ADD;
    waterTarget.blend_state.src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
    waterTarget.blend_state.dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
    waterTarget.blend_state.alpha_blend_op = SDL_GPU_BLENDOP_ADD;

    SDL_GPUGraphicsPipelineCreateInfo wp = cp;
    wp.vertex_shader = wVs;
    wp.fragment_shader = wFs;
    wp.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    wp.depth_stencil_state.enable_depth_write = true;
    wp.target_info.color_target_descriptions = &waterTarget;

    waterPipeline_ = SDL_CreateGPUGraphicsPipeline(dev, &wp);
    SDL_ReleaseGPUShader(dev, wVs);
    SDL_ReleaseGPUShader(dev, wFs);
    if (!waterPipeline_) {
        std::fprintf(stderr, "[terrain] Failed to create waterPipeline: %s\n", SDL_GetError());
        return false;
    }

    if (!initWaveRing(innerWave_, dev, derivean::VoxelWaveCellEdge) ||
        !initWaveRing(outerWave_, dev, derivean::OuterVoxelWaveCellEdge)) {
        std::fprintf(stderr, "[terrain] Failed to create voxel wave optics textures\n");
        return false;
    }
    return true;
}

bool TerrainRenderer::initWaveRing(DynamicWaveRing& ring, SDL_GPUDevice* device, double defaultCellEdge) {
    ring.cellEdge = defaultCellEdge;
    std::vector<uint8_t> initOptics(size_t(derivean::VoxelWaveGridSide * derivean::VoxelWaveGridSide * 4), 0u);
    for (size_t p = 0; p < size_t(derivean::VoxelWaveGridSide * derivean::VoxelWaveGridSide); ++p) {
        initOptics[p * 4 + 2] = 128u;
        initOptics[p * 4 + 3] = 128u;
    }
    ring.opticsTex = createTextureRgba8(device, initOptics.data(),
                                        uint32_t(derivean::VoxelWaveGridSide),
                                        uint32_t(derivean::VoxelWaveGridSide), false);
    return ring.opticsTex != nullptr;
}

void TerrainRenderer::resetWaveRing(DynamicWaveRing& ring) {
    ring.faceCount = 0;
    ring.revision = 0;
    ring.active = false;
}

void TerrainRenderer::destroyWaveRing(DynamicWaveRing& ring, SDL_GPUDevice* device) {
    ring.faceCount = 0;
    ring.revision = 0;
    ring.active = false;
    if (ring.buf) { SDL_ReleaseGPUBuffer(device, ring.buf); ring.buf = nullptr; }
    if (ring.transfer) { SDL_ReleaseGPUTransferBuffer(device, ring.transfer); ring.transfer = nullptr; }
    ring.capacityFaces = 0;
    ring.transferBytes = 0;
    if (ring.opticsTex) { SDL_ReleaseGPUTexture(device, ring.opticsTex); ring.opticsTex = nullptr; }
    if (ring.opticsStaging) { SDL_ReleaseGPUTransferBuffer(device, ring.opticsStaging); ring.opticsStaging = nullptr; }
    ring.opticsStagingCap = 0;
}

void TerrainRenderer::ingestWaveRing(DynamicWaveRing& ring, bool active, uint64_t revision,
                                     const std::optional<derivean::VoxelWaveMesh>& mesh,
                                     SDL_GPUDevice* device, SDL_GPUCopyPass* copyPass) {
    if (!active) {
        ring.faceCount = 0;
        ring.active = false;
        ring.revision = revision;
        return;
    }
    if (revision == ring.revision) return;
    ring.revision = revision;
    if (!mesh || mesh->empty()) {
        ring.faceCount = 0;
        ring.active = false;
        return;
    }
    const auto& vm = *mesh;
    ring.scratch.clear();
    for (const auto& bucket : vm.buckets) {
        if (bucket.faces.empty()) continue;
        packEngineFaces(bucket.faces, 0, {0, 0, 0}, 0, ring.scratch, bucket.openOcean, bucket.saline);
    }
    ring.faceCount = uint32_t(ring.scratch.size());
    if (ring.faceCount == 0) {
        ring.active = false;
        return;
    }
    if (!ring.buf || ring.faceCount > ring.capacityFaces) {
        if (ring.buf) SDL_ReleaseGPUBuffer(device, ring.buf);
        ring.capacityFaces = std::max(ring.faceCount + (ring.faceCount >> 1), 8192u);
        SDL_GPUBufferCreateInfo binfo{};
        binfo.usage = SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ;
        binfo.size = ring.capacityFaces * uint32_t(sizeof(PackedFace));
        ring.buf = SDL_CreateGPUBuffer(device, &binfo);
    }
    const uint32_t byteLen = ring.faceCount * uint32_t(sizeof(PackedFace));
    if (!ring.transfer || ring.transferBytes < byteLen) {
        if (ring.transfer) SDL_ReleaseGPUTransferBuffer(device, ring.transfer);
        const uint32_t capBytes = ring.capacityFaces * uint32_t(sizeof(PackedFace));
        SDL_GPUTransferBufferCreateInfo tinfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, capBytes, 0};
        ring.transfer = SDL_CreateGPUTransferBuffer(device, &tinfo);
        ring.transferBytes = ring.transfer ? capBytes : 0u;
    }
    if (ring.buf && ring.transfer) {
        if (void* dst = SDL_MapGPUTransferBuffer(device, ring.transfer, true)) {
            std::memcpy(dst, ring.scratch.data(), byteLen);
            SDL_UnmapGPUTransferBuffer(device, ring.transfer);
            SDL_GPUTransferBufferLocation src{ring.transfer, 0};
            SDL_GPUBufferRegion region{ring.buf, 0, byteLen};
            SDL_UploadToGPUBuffer(copyPass, &src, &region, true);
        }
    }
    if (ring.opticsTex && vm.opticsRgba.size() == size_t(derivean::VoxelWaveGridSide * derivean::VoxelWaveGridSide * 4)) {
        uploadTextureRgba8(device, copyPass, ring.opticsStaging, ring.opticsStagingCap,
                           ring.opticsTex, vm.opticsRgba.data(),
                           uint32_t(derivean::VoxelWaveGridSide), uint32_t(derivean::VoxelWaveGridSide));
    }
    ring.cellEdge = vm.cellEdge;
    ring.home = {vm.homeCells.x, vm.homeCells.y, vm.homeCells.z};
    ring.bounds = {vm.minX, vm.maxX, vm.minZ, vm.maxZ};
    ring.active = (ring.buf != nullptr);
}

void TerrainRenderer::resetWorld(SDL_GPUDevice* device) {
    for (auto& b : terrainBatches_) b.clear();
    for (auto& b : waterBatches_) b.clear();
    for (auto& [k, vw] : voxelWater_) {
        if (device && vw.buf) SDL_ReleaseGPUBuffer(device, vw.buf);
    }
    voxelWater_.clear();
    farChunkLevel_.clear();
    hasCachedTerrainRows_ = false;
    resetWaveRing(innerWave_);
    resetWaveRing(outerWave_);
}

void TerrainRenderer::destroy(SDL_GPUDevice* device) {
    if (!device) return;
    for (auto& b : terrainBatches_) b.destroy(device);
    for (auto& b : waterBatches_) b.destroy(device);
    for (auto& [k, vw] : voxelWater_) {
        if (vw.buf) SDL_ReleaseGPUBuffer(device, vw.buf);
    }
    voxelWater_.clear();
    farChunkLevel_.clear();
    hasCachedTerrainRows_ = false;
    destroyWaveRing(innerWave_, device);
    destroyWaveRing(outerWave_, device);
    if (cubePipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, cubePipeline_); cubePipeline_ = nullptr; }
    if (shadowPipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, shadowPipeline_); shadowPipeline_ = nullptr; }
    if (waterPipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, waterPipeline_); waterPipeline_ = nullptr; }
}

void TerrainRenderer::ingestFrame(const derivean::Frame& frame, const CameraMatrices& cam,
                                  SDL_GPUDevice* device, SDL_GPUCopyPass* copyPass,
                                  std::vector<SDL_GPUTransferBuffer*>& frameStaging) {
    if (frame.sphere.recentered) {
        resetWorld(device);
    }

    // Remove dropped far chunks BEFORE anchor shift so stale far chunks never wrap int16 coords.
    for (uint32_t id : frame.cubes.removed) {
        if (auto it = farChunkLevel_.find(id); it != farChunkLevel_.end()) {
            const int lvl = it->second;
            terrainBatches_[lvl].removeChunk(id);
            waterBatches_[lvl].removeChunk(id);
            farChunkLevel_.erase(it);
        }
    }
    for (int lvl = 0; lvl < int(MaxCubeLevels); ++lvl) {
        terrainBatches_[lvl].ensureAnchorNear(frame.eye);
        waterBatches_[lvl].ensureAnchorNear(frame.eye);
    }

    // 1. Level 0 voxel chunks (unloaded + updated solid & sub-voxel water meshes).
    for (const auto& cell : frame.unloaded) {
        const uint64_t k = packCellKey(cell);
        terrainBatches_[0].removeChunk(k);
        if (auto it = voxelWater_.find(k); it != voxelWater_.end()) {
            if (it->second.buf) SDL_ReleaseGPUBuffer(device, it->second.buf);
            voxelWater_.erase(it);
        }
    }
    for (const auto& chunk : frame.chunks) {
        const std::array<int32_t, 3> home = {
            chunk.key.x * derivean::ChunkSide,
            chunk.key.y * derivean::ChunkSide,
            chunk.key.z * derivean::ChunkSide,
        };
        terrainBatches_[0].setChunk(packCellKey(chunk.key), chunk.faces, home);
    }
    for (const auto& wchunk : frame.waterMeshes) {
        const uint64_t k = packCellKey(wchunk.key);
        if (wchunk.faces.empty()) {
            if (auto it = voxelWater_.find(k); it != voxelWater_.end()) {
                if (it->second.buf) SDL_ReleaseGPUBuffer(device, it->second.buf);
                voxelWater_.erase(it);
            }
            continue;
        }
        std::vector<PackedFace> packed;
        packEngineFaces(wchunk.faces, 0, {0, 0, 0}, 0, packed);
        auto& vw = voxelWater_[k];
        vw.origin = wchunk.origin;
        vw.faceCount = uint32_t(packed.size());
        if (!vw.buf || vw.faceCount > vw.capacityFaces) {
            if (vw.buf) SDL_ReleaseGPUBuffer(device, vw.buf);
            vw.capacityFaces = std::max(vw.faceCount + (vw.faceCount >> 1), 64u);
            SDL_GPUBufferCreateInfo binfo{};
            binfo.usage = SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ;
            binfo.size = vw.capacityFaces * uint32_t(sizeof(PackedFace));
            vw.buf = SDL_CreateGPUBuffer(device, &binfo);
        }
        if (vw.buf && !packed.empty()) {
            const uint32_t byteLen = vw.faceCount * uint32_t(sizeof(PackedFace));
            SDL_GPUTransferBufferCreateInfo tinfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, byteLen, 0};
            if (SDL_GPUTransferBuffer* tb = SDL_CreateGPUTransferBuffer(device, &tinfo)) {
                if (void* dst = SDL_MapGPUTransferBuffer(device, tb, false)) {
                    std::memcpy(dst, packed.data(), byteLen);
                    SDL_UnmapGPUTransferBuffer(device, tb);
                    SDL_GPUTransferBufferLocation src{tb, 0};
                    SDL_GPUBufferRegion region{vw.buf, 0, byteLen};
                    SDL_UploadToGPUBuffer(copyPass, &src, &region, false);
                    frameStaging.push_back(tb);
                } else {
                    SDL_ReleaseGPUTransferBuffer(device, tb);
                }
            }
        }
    }

    // 1b. Nested physical SWE voxel-wave rings: inner 40x40 m @ 25 cm (30 Hz) + outer 200x200 m @ 1.25 m (15 Hz).
    ingestWaveRing(innerWave_, frame.voxelWaveActive, frame.voxelWaveRevision, frame.voxelWaveMesh, device, copyPass);
    ingestWaveRing(outerWave_, frame.outerWaveActive, frame.outerWaveRevision, frame.outerWaveMesh, device, copyPass);

    // 2. Far-cube LOD chunks (levels 1..14) + ocean/lake standing water sheets.
    for (const auto& fc : frame.cubes.added) {
        if (fc.level < 1 || fc.level >= int(MaxCubeLevels)) continue;
        farChunkLevel_[fc.id] = fc.level;
        const std::array<int32_t, 3> home = {
            fc.at.x * derivean::CubeSide,
            fc.at.y * derivean::CubeSide,
            fc.at.z * derivean::CubeSide,
        };
        terrainBatches_[fc.level].setChunk(fc.id, fc.faces, home);

        if (!fc.water.empty()) {
            auto& wb = waterBatches_[fc.level];
            const auto anchor = wb.anchorCubes();
            const double yEdge = wb.yEdge();
            std::vector<PackedFace> packedWater;
            for (const auto& sheet : fc.water) {
                const double yExact = sheet.level / yEdge;
                const int32_t yCube = int32_t(std::floor(yExact));
                const uint8_t rise = uint8_t(std::clamp(std::lround((yExact - double(yCube)) * 256.0), 0L, 255L));
                const std::array<int32_t, 3> relHome = {
                    fc.at.x * derivean::CubeSide - anchor[0],
                    yCube - anchor[1],
                    fc.at.z * derivean::CubeSide - anchor[2],
                };
                packEngineFaces(sheet.faces, fc.level, relHome, rise, packedWater, sheet.openOcean, sheet.saline);
            }
            wb.setPackedChunk(fc.id, packedWater, home);
        } else {
            waterBatches_[fc.level].removeChunk(fc.id);
        }
    }

    // 2b. Seal watertight LOD inner capFaces & outer skirtFaces (DREV-044 — eliminates all white skyline hairline cracks!).
    buildLevelRows(frame, cam, cachedTerrainRows_);
    hasCachedTerrainRows_ = true;
    const auto& rows = cachedTerrainRows_;
    for (int lvl = 0; lvl < int(MaxCubeLevels); ++lvl) {
        const double edge = terrainBatches_[lvl].edge();
        const auto& row = rows[lvl];
        std::optional<CubeCut> ownCut, innerCut;
        if (row.ownMinAndEdge.x < row.ownMaxAndPad.x && row.ownMinAndEdge.z < row.ownMaxAndPad.z) {
            ownCut = CubeCut{
                int32_t(std::llround((double(row.ownMinAndEdge.x) + cam.renderOrigin[0]) / edge)),
                int32_t(std::llround((double(row.ownMaxAndPad.x) + cam.renderOrigin[0]) / edge)),
                int32_t(std::llround((double(row.ownMinAndEdge.z) + cam.renderOrigin[2]) / edge)),
                int32_t(std::llround((double(row.ownMaxAndPad.z) + cam.renderOrigin[2]) / edge)),
            };
        }
        if (row.innerMinAndZero.x < row.innerMaxAndYEdge.x && row.innerMinAndZero.z < row.innerMaxAndYEdge.z) {
            innerCut = CubeCut{
                int32_t(std::llround((double(row.innerMinAndZero.x) + cam.renderOrigin[0]) / edge)),
                int32_t(std::llround((double(row.innerMaxAndYEdge.x) + cam.renderOrigin[0]) / edge)),
                int32_t(std::llround((double(row.innerMinAndZero.z) + cam.renderOrigin[2]) / edge)),
                int32_t(std::llround((double(row.innerMaxAndYEdge.z) + cam.renderOrigin[2]) / edge)),
            };
        }
        const int side = (lvl == 0) ? derivean::ChunkSide : derivean::CubeSide;
        terrainBatches_[lvl].updateLodSeams(innerCut, ownCut, side);
    }

    // 3. Upload all dirty spans to GPU & compute batch fragmentation ratio (activeFaceLimit / liveFaceCount).
    stats_.terrainFaces = 0;
    stats_.waterFaces = (innerWave_.active ? uint64_t(innerWave_.faceCount) : 0ULL)
                      + (outerWave_.active ? uint64_t(outerWave_.faceCount) : 0ULL);
    uint64_t totalActiveSlots = 0;
    uint64_t totalLiveFaces = 0;
    for (int lvl = 0; lvl < int(MaxCubeLevels); ++lvl) {
        terrainBatches_[lvl].syncToGpu(device, copyPass, frameStaging);
        const uint64_t tLive = terrainBatches_[lvl].liveFaceCount();
        stats_.terrainFaces += tLive;
        totalLiveFaces += tLive;
        totalActiveSlots += terrainBatches_[lvl].activeFaceLimit();
        if (lvl >= 1) {
            waterBatches_[lvl].syncToGpu(device, copyPass, frameStaging);
            const uint64_t wLive = waterBatches_[lvl].liveFaceCount();
            stats_.waterFaces += wLive;
            totalLiveFaces += wLive;
            totalActiveSlots += waterBatches_[lvl].activeFaceLimit();
        }
    }
    stats_.batchFillRatio = totalLiveFaces > 0 ? float(double(totalActiveSlots) / double(totalLiveFaces)) : 1.0f;
    for (const auto& [k, vw] : voxelWater_) stats_.waterFaces += vw.faceCount;
}

void TerrainRenderer::buildLevelRows(const derivean::Frame& frame, const CameraMatrices& cam,
                                     std::array<LevelRowGpu, MaxCubeLevels>& outRows, bool isWater) const {
    constexpr double kHuge = 1e9;
    struct Box2 {
        double minX{kHuge}, maxX{-kHuge}, minZ{kHuge}, maxZ{-kHuge};
        bool valid() const { return minX < maxX && minZ < maxZ; }
    };
    const auto holds = [](const Box2& outer, const Box2& inner) {
        return outer.minX <= inner.minX && outer.minZ <= inner.minZ &&
               outer.maxX >= inner.maxX && outer.maxZ >= inner.maxZ;
    };
    const auto snapped = [](const Box2& b, double step) -> Box2 {
        const double x0 = std::ceil(b.minX / step) * step;
        const double z0 = std::ceil(b.minZ / step) * step;
        const double x1 = std::floor(b.maxX / step) * step;
        const double z1 = std::floor(b.maxZ / step) * step;
        return (x0 < x1 && z0 < z1) ? Box2{x0, x1, z0, z1} : Box2{};
    };
    const auto shared = [](const Box2& a, const Box2& b) -> Box2 {
        Box2 r{std::max(a.minX, b.minX), std::min(a.maxX, b.maxX),
               std::max(a.minZ, b.minZ), std::min(a.maxZ, b.maxZ)};
        return r.valid() ? r : Box2{};
    };

    // Default every level to Nowhere (+1e9..-1e9) so unsettled levels never bleed through near terrain!
    for (uint32_t i = 0; i < MaxCubeLevels; ++i) {
        const auto& refBatch = isWater ? waterBatches_[i] : terrainBatches_[i];
        const float edge = float(refBatch.edge());
        const float yEdge = float(refBatch.yEdge());
        outRows[i].ownMinAndEdge = glm::vec4(float(kHuge), float(kHuge), float(kHuge), edge);
        outRows[i].ownMaxAndPad = glm::vec4(float(-kHuge), float(-kHuge), float(-kHuge), 0.0f);
        outRows[i].innerMinAndZero = glm::vec4(float(kHuge), float(kHuge), float(kHuge), 0.0f);
        outRows[i].innerMaxAndYEdge = glm::vec4(float(-kHuge), float(-kHuge), float(-kHuge), yEdge);
    }

    struct DrawnLevel {
        int level{};
        double edge{};
        Box2 own{};
    };
    std::vector<DrawnLevel> drawn;
    drawn.reserve(MaxCubeLevels);

    const bool anyVoxelWave = outerWave_.active || innerWave_.active;
    if (isWater && outerWave_.active) {
        // Outer 200x200 m + inner 40x40 m physical SWE rings own the near water domain; clip coarser WaterSheets outside.
        Box2 wb{outerWave_.bounds[0] + 2.5, outerWave_.bounds[1] - 2.5,
                outerWave_.bounds[2] + 2.5, outerWave_.bounds[3] - 2.5};
        if (wb.valid()) drawn.push_back({0, outerWave_.cellEdge, wb});
    } else if (isWater && innerWave_.active) {
        // Inner 40x40 m physical SWE ring owns the near domain when outer ring is inactive.
        Box2 wb{innerWave_.bounds[0] + 0.5, innerWave_.bounds[1] - 0.5,
                innerWave_.bounds[2] + 0.5, innerWave_.bounds[3] - 0.5};
        if (wb.valid()) drawn.push_back({0, innerWave_.cellEdge, wb});
    } else if (frame.voxelBox) {
        Box2 b{frame.voxelBox->min[0], frame.voxelBox->max[0], frame.voxelBox->min[2], frame.voxelBox->max[2]};
        if (b.valid()) drawn.push_back({0, derivean::VoxelSize, b});
    }
    for (const auto& lv : frame.cubeLevels) {
        if (lv.level < 1 || lv.level >= int(MaxCubeLevels) || !lv.box) continue;
        Box2 b{lv.box->min[0], lv.box->max[0], lv.box->min[2], lv.box->max[2]};
        if (!b.valid()) continue;
        if (drawn.empty() || holds(b, drawn.back().own)) {
            drawn.push_back({lv.level, terrainBatches_[lv.level].edge(), b});
        }
    }

    // Snap each level's outer square onto the next coarser level's cube lattice and nest strictly inward.
    for (size_t i = 0; i + 1 < drawn.size(); ++i) {
        drawn[i].own = snapped(drawn[i].own, drawn[i + 1].edge);
    }
    for (int i = int(drawn.size()) - 2; i >= 0; --i) {
        drawn[i].own = shared(drawn[i].own, drawn[i + 1].own);
    }

    const auto toRowMin = [&](const Box2& b) {
        return glm::vec3(float(b.minX - cam.renderOrigin[0]), float(-kHuge), float(b.minZ - cam.renderOrigin[2]));
    };
    const auto toRowMax = [&](const Box2& b) {
        return glm::vec3(float(b.maxX - cam.renderOrigin[0]), float(kHuge), float(b.maxZ - cam.renderOrigin[2]));
    };

    Box2 prev{};
    for (const auto& d : drawn) {
        if (!d.own.valid()) continue;
        auto& row = outRows[d.level];
        const glm::vec3 oMin = toRowMin(d.own);
        const glm::vec3 oMax = toRowMax(d.own);
        row.ownMinAndEdge.x = oMin.x;
        row.ownMinAndEdge.y = oMin.y;
        row.ownMinAndEdge.z = oMin.z;
        row.ownMaxAndPad.x = oMax.x;
        row.ownMaxAndPad.y = oMax.y;
        row.ownMaxAndPad.z = oMax.z;
        // Close grazing vertical height-step slits at the 100 m outer SWE -> WaterSheet perimeter (1.25 m = 1 outer cell,
        // where both rings share identical flat normals & optics), while keeping level 1..14 sheets overlap-free (0.002 m).
        row.ownMaxAndPad.w = isWater ? (d.level == 0 ? 1.25f : 0.002f) : 0.0f;

        if (prev.valid()) {
            const glm::vec3 iMin = toRowMin(prev);
            const glm::vec3 iMax = toRowMax(prev);
            row.innerMinAndZero.x = iMin.x;
            row.innerMinAndZero.y = iMin.y;
            row.innerMinAndZero.z = iMin.z;
            row.innerMaxAndYEdge.x = iMax.x;
            row.innerMaxAndYEdge.y = iMax.y;
            row.innerMaxAndYEdge.z = iMax.z;
        }
        // Standing ocean/lake WaterSheets begin at level 1 unless physical SWE rings own level 0.
        if (!isWater || anyVoxelWave || d.level > 0) {
            prev = d.own;
        }
    }
}

void TerrainRenderer::drawShadows(SDL_GPUCommandBuffer* cmd, const GpuContext& gpu,
                                  const derivean::Frame& frame, const CameraMatrices& cam,
                                  const SkyUniforms& sky, ShadowFragUniforms& outShadow) {
    const glm::vec3 sunDir(sky.sunDirAndEclipse.x, sky.sunDirAndEclipse.y, sky.sunDirAndEclipse.z);
    const glm::vec3 moonDir(sky.moonDirAndIllum.x, sky.moonDirAndIllum.y, sky.moonDirAndIllum.z);
    const bool sunAbove = sunDir.y > -0.016f && sky.sunDirAndEclipse.w < 0.98f;
    // At night (`sunDir.y <= -0.02`), repurpose the 4 terrain shadow cascades for Moon occlusion on the ocean!
    const bool moonAbove = !sunAbove && (sunDir.y <= -0.02f) && (moonDir.y > 0.015f)
        && (sky.moonDirAndIllum.w > 0.04f) && (sky.moonSunwardAndUmbra.w < 0.92f);
    const bool castShadows = sunAbove || moonAbove;
    outShadow.cascadeSplits = glm::vec4(48.0f, 220.0f, 1200.0f, 6500.0f);
    outShadow.shadowParams = glm::vec4(1.0f / float(ShadowCascadeSizes[0]), 0.0022f, castShadows ? 1.0f : 0.0f, 0.0f);
    if (!castShadows) return;
    const glm::vec3 lightDir = sunAbove ? sunDir : moonDir;

    if (!hasCachedTerrainRows_) {
        buildLevelRows(frame, cam, cachedTerrainRows_);
        hasCachedTerrainRows_ = true;
    }
    const auto& rows = cachedTerrainRows_;

    constexpr std::array<float, 4> kHalfExtents = {56.0f, 240.0f, 1250.0f, 6800.0f};
    constexpr std::array<int, 4> kMinLevel = {0, 0, 2, 5};
    constexpr std::array<int, 4> kMaxLevel = {4, 6, 9, 13};

    for (int c = 0; c < ShadowCascadeCount; ++c) {
        outShadow.lightViewProj[c] = buildOrthoLightMatrix(cam.eyeRender, cam.renderOrigin, lightDir, kHalfExtents[c], ShadowCascadeSizes[c]);

        SDL_GPUDepthStencilTargetInfo ds{};
        ds.texture = gpu.shadowMap(c);
        ds.clear_depth = 1.0f;
        ds.load_op = SDL_GPU_LOADOP_CLEAR;
        ds.store_op = SDL_GPU_STOREOP_STORE;

        SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(cmd, nullptr, 0, &ds);
        SDL_BindGPUGraphicsPipeline(pass, shadowPipeline_);

        for (int lvl = kMinLevel[c]; lvl <= kMaxLevel[c]; ++lvl) {
            const auto& batch = terrainBatches_[lvl];
            if (!batch.buffer() || batch.activeFaceLimit() == 0) continue;
            // Skip LOD levels whose active own-box is empty (avoids submitting zero-output full-buffer vertex passes).
            const auto& r = rows[lvl];
            if (r.ownMinAndEdge.x > r.ownMaxAndPad.x || r.ownMinAndEdge.z > r.ownMaxAndPad.z) continue;
            const auto anc = batch.anchorCubes();
            const glm::vec3 anchorRender(
                float(double(anc[0]) * batch.edge() - cam.renderOrigin[0]),
                float(double(anc[1]) * batch.yEdge() - cam.renderOrigin[1]),
                float(double(anc[2]) * batch.edge() - cam.renderOrigin[2]));

            ShadowVertUniforms sv{};
            sv.lightViewProj = outShadow.lightViewProj[c];
            sv.anchorAndScale = glm::vec4(anchorRender, float(batch.edge()));
            sv.extra = glm::vec4(float(batch.yEdge()), sky.skyGlowAndRadius.w, cam.eyeRender.x, cam.eyeRender.z);
            sv.row = rows[lvl];

            SDL_PushGPUVertexUniformData(cmd, 0, &sv, sizeof(sv));
            SDL_GPUBuffer* buf = batch.buffer();
            SDL_BindGPUVertexStorageBuffers(pass, 0, &buf, 1);
            SDL_DrawGPUPrimitives(pass, batch.activeFaceLimit() * 6u, 1, 0, 0);
        }
        SDL_EndGPURenderPass(pass);
    }
}

void TerrainRenderer::drawTerrain(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass, const GpuContext& gpu,
                                  SDL_GPUTexture* snowTex, SDL_GPUTexture* waterFlowTex, SDL_GPUTexture* meltTex,
                                  const derivean::Frame& frame, const CameraMatrices& cam,
                                  const SkyUniforms& sky, const ShadowFragUniforms& shadowUniforms,
                                  float elapsedSec) {
    CubeUniforms cu{};
    cu.viewProj = cam.viewProj;
    cu.view = cam.view;
    cu.eyeAndRadius = glm::vec4(cam.eyeRender, float(frame.sphere.radius));
    // Euclidean positive wrap mod 20000 m is an exact integer multiple of 1/0.004 (250 m) and 1/0.025 (40 m) in evalGroundTone.
    const auto wrap20k = [](double v) { return float(v - std::floor(v / 20000.0) * 20000.0); };
    cu.grainAnchor = glm::vec4(
        wrap20k(cam.renderOrigin[0]),
        wrap20k(cam.renderOrigin[1]),
        wrap20k(cam.renderOrigin[2]),
        magmaId_);
    if (!hasCachedTerrainRows_) {
        buildLevelRows(frame, cam, cachedTerrainRows_);
        hasCachedTerrainRows_ = true;
    }
    cu.levels = cachedTerrainRows_;

    if (!snowTex || !waterFlowTex || !meltTex) return;
    ShadowFragUniforms sh = shadowUniforms;
    sh.shadowParams.w = float(std::clamp(frame.weather.snowpack / 20.0, 0.0, 1.0));

    SDL_BindGPUGraphicsPipeline(pass, cubePipeline_);
    SDL_PushGPUFragmentUniformData(cmd, 1, &sky, sizeof(sky));
    SDL_PushGPUFragmentUniformData(cmd, 2, &sh, sizeof(sh));
    SDL_PushGPUFragmentUniformData(cmd, 3, &palette_, sizeof(palette_));

    SDL_GPUTextureSamplerBinding sMaps[9] = {
        {gpu.shadowMap(0), gpu.nearestClamp()},
        {gpu.shadowMap(1), gpu.nearestClamp()},
        {gpu.shadowMap(2), gpu.nearestClamp()},
        {gpu.shadowMap(3), gpu.nearestClamp()},
        {gpu.cloudShadowMap(0), gpu.linearClamp()},
        {gpu.cloudShadowMap(1), gpu.linearClamp()},
        {snowTex, gpu.nearestClamp()},
        {waterFlowTex, gpu.nearestClamp()},
        {meltTex, gpu.nearestClamp()},
    };
    SDL_BindGPUFragmentSamplers(pass, 0, sMaps, 9);

    stats_.drawCalls = 0;
    for (int lvl = 0; lvl < int(MaxCubeLevels); ++lvl) {
        const auto& batch = terrainBatches_[lvl];
        if (!batch.buffer() || batch.activeFaceLimit() == 0) continue;
        const auto anc = batch.anchorCubes();
        cu.anchorAndTime = glm::vec4(
            float(double(anc[0]) * batch.edge() - cam.renderOrigin[0]),
            float(double(anc[1]) * batch.yEdge() - cam.renderOrigin[1]),
            float(double(anc[2]) * batch.edge() - cam.renderOrigin[2]),
            elapsedSec);
        cu.scaleAndClip = glm::vec4(float(batch.edge()), float(batch.yEdge()), 1.0f, float(Material::VolcanicAsh));

        SDL_PushGPUVertexUniformData(cmd, 0, &cu, sizeof(cu));
        SDL_PushGPUFragmentUniformData(cmd, 0, &cu, sizeof(cu));
        SDL_GPUBuffer* buf = batch.buffer();
        SDL_BindGPUVertexStorageBuffers(pass, 0, &buf, 1);
        SDL_DrawGPUPrimitives(pass, batch.activeFaceLimit() * 6u, 1, 0, 0);
        ++stats_.drawCalls;
    }
}

void TerrainRenderer::drawWater(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass, const GpuContext& gpu,
                                SDL_GPUTexture* waterFlowTex,
                                const derivean::Frame& frame, const CameraMatrices& cam,
                                const SkyUniforms& sky, const WaveUniforms& waveUniforms,
                                const ShadowFragUniforms& shadowUniforms, float elapsedSec) {
    if (!waterFlowTex || !innerWave_.opticsTex || !outerWave_.opticsTex) return;
    CubeUniforms cu{};
    cu.viewProj = cam.viewProj;
    cu.view = cam.view;
    cu.eyeAndRadius = glm::vec4(cam.eyeRender, float(frame.sphere.radius));
    cu.grainAnchor = glm::vec4(
        float(std::fmod(cam.renderOrigin[0], 4096.0)),
        float(std::fmod(cam.renderOrigin[1], 4096.0)),
        float(std::fmod(cam.renderOrigin[2], 4096.0)),
        -1.0f);
    buildLevelRows(frame, cam, cu.levels, true);

    SDL_BindGPUGraphicsPipeline(pass, waterPipeline_);
    SDL_PushGPUVertexUniformData(cmd, 1, &waveUniforms, sizeof(waveUniforms));
    SDL_PushGPUFragmentUniformData(cmd, 1, &sky, sizeof(sky));
    SDL_PushGPUFragmentUniformData(cmd, 2, &waveUniforms, sizeof(waveUniforms));
    SDL_PushGPUFragmentUniformData(cmd, 3, &shadowUniforms, sizeof(shadowUniforms));
    SDL_GPUTextureSamplerBinding wTex[10] = {
        {gpu.bedDepth(), gpu.nearestClamp()},
        {gpu.shadowMap(0), gpu.nearestClamp()},
        {gpu.shadowMap(1), gpu.nearestClamp()},
        {gpu.shadowMap(2), gpu.nearestClamp()},
        {gpu.shadowMap(3), gpu.nearestClamp()},
        {gpu.cloudShadowMap(0), gpu.linearClamp()},
        {gpu.cloudShadowMap(1), gpu.linearClamp()},
        {waterFlowTex, gpu.nearestClamp()},
        {innerWave_.opticsTex, gpu.linearClamp()},
        {outerWave_.opticsTex, gpu.linearClamp()},
    };
    SDL_BindGPUFragmentSamplers(pass, 0, wTex, 10);
    SDL_BindGPUVertexSamplers(pass, 0, &wTex[7], 1);

    // 1. Per-chunk sub-voxel flowing water meshes (edge = VoxelSize / WaterUnits = 1/2048 m, no LOD clip).
    constexpr float kWaterUnitEdge = float(derivean::VoxelSize) / float(derivean::WaterUnits);
    for (const auto& [k, vw] : voxelWater_) {
        if (!vw.buf || vw.faceCount == 0) continue;
        cu.anchorAndTime = glm::vec4(
            float(vw.origin[0] - cam.renderOrigin[0]),
            float(vw.origin[1] - cam.renderOrigin[1]),
            float(vw.origin[2] - cam.renderOrigin[2]),
            elapsedSec);
        cu.scaleAndClip = glm::vec4(kWaterUnitEdge, kWaterUnitEdge, 0.0f, -1.0f);
        SDL_PushGPUVertexUniformData(cmd, 0, &cu, sizeof(cu));
        SDL_PushGPUFragmentUniformData(cmd, 0, &cu, sizeof(cu));
        SDL_GPUBuffer* buf = vw.buf;
        SDL_BindGPUVertexStorageBuffers(pass, 0, &buf, 1);
        SDL_DrawGPUPrimitives(pass, vw.faceCount * 6u, 1, 0, 0);
        ++stats_.drawCalls;
    }

    // 1b. Nested physical SWE voxel-wave rings: inner 40x40 m (tag 0.0) & outer 200x200 m (tag -2.0).
    const auto drawWaveRing = [&](const DynamicWaveRing& ring, float tag) {
        if (!ring.active || !ring.buf || ring.faceCount == 0) return;
        cu.anchorAndTime = glm::vec4(
            float(double(ring.home[0]) * ring.cellEdge - cam.renderOrigin[0]),
            float(double(ring.home[1]) * derivean::VoxelWaveYEdge - cam.renderOrigin[1]),
            float(double(ring.home[2]) * ring.cellEdge - cam.renderOrigin[2]),
            elapsedSec);
        cu.scaleAndClip = glm::vec4(float(ring.cellEdge), float(derivean::VoxelWaveYEdge), 1.0f, tag);
        SDL_PushGPUVertexUniformData(cmd, 0, &cu, sizeof(cu));
        SDL_PushGPUFragmentUniformData(cmd, 0, &cu, sizeof(cu));
        SDL_GPUBuffer* buf = ring.buf;
        SDL_BindGPUVertexStorageBuffers(pass, 0, &buf, 1);
        SDL_DrawGPUPrimitives(pass, ring.faceCount * 6u, 1, 0, 0);
        ++stats_.drawCalls;
    };
    drawWaveRing(innerWave_, 0.0f);
    drawWaveRing(outerWave_, -2.0f);

    // 2. Far-cube ocean & inland lake WaterSheets (levels 1..14, skipping rings fully subsumed by outerWave_).
    for (int lvl = 1; lvl < int(MaxCubeLevels); ++lvl) {
        const auto& batch = waterBatches_[lvl];
        if (!batch.buffer() || batch.activeFaceLimit() == 0) continue;
        const auto& r = cu.levels[lvl];
        if (r.ownMinAndEdge.x > r.ownMaxAndPad.x || r.ownMinAndEdge.z > r.ownMaxAndPad.z) continue;
        const auto anc = batch.anchorCubes();
        cu.anchorAndTime = glm::vec4(
            float(double(anc[0]) * batch.edge() - cam.renderOrigin[0]),
            float(double(anc[1]) * batch.yEdge() - cam.renderOrigin[1]),
            float(double(anc[2]) * batch.edge() - cam.renderOrigin[2]),
            elapsedSec);
        cu.scaleAndClip = glm::vec4(float(batch.edge()), float(batch.yEdge()), 1.0f, float(lvl));

        SDL_PushGPUVertexUniformData(cmd, 0, &cu, sizeof(cu));
        SDL_PushGPUFragmentUniformData(cmd, 0, &cu, sizeof(cu));
        SDL_GPUBuffer* buf = batch.buffer();
        SDL_BindGPUVertexStorageBuffers(pass, 0, &buf, 1);
        SDL_DrawGPUPrimitives(pass, batch.activeFaceLimit() * 6u, 1, 0, 0);
        ++stats_.drawCalls;
    }
}

} // namespace derivean::render
