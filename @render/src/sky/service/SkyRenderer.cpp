#include "sky/service/SkyRenderer.hpp"
#include "resource/fn/Resources.hpp"
#include "sky/fn/SkyLight.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::render {
namespace {

uint16_t readU16LE(const uint8_t* p) {
    return uint16_t(p[0]) | (uint16_t(p[1]) << 8);
}

int16_t readI16LE(const uint8_t* p) {
    return static_cast<int16_t>(readU16LE(p));
}

SDL_GPUTexture* makeFallbackTexture(SDL_GPUDevice* device) {
    const uint8_t px[4] = {0, 0, 0, 255};
    return createTextureRgba8(device, px, 1, 1, false);
}

} // namespace

bool SkyRenderer::init(GpuContext& gpu) {
    SDL_GPUDevice* dev = gpu.device();

    // 1. Sky dome pipeline (depth == 0.0 in reversed-Z -> full hardware Early-Z sky rejection behind terrain).
    SDL_GPUShader* skyVs = loadEmbeddedShader(dev, {"shader/sky/Sky.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 1});
    SDL_GPUShader* skyFs = loadEmbeddedShader(dev, {"shader/sky/Sky.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 2, 0, 0, 1});
    if (!skyVs || !skyFs) {
        if (skyVs) SDL_ReleaseGPUShader(dev, skyVs);
        if (skyFs) SDL_ReleaseGPUShader(dev, skyFs);
        return false;
    }

    SDL_GPUColorTargetDescription hdrTarget{};
    hdrTarget.format = gpu.hdrFormat();

    SDL_GPUGraphicsPipelineCreateInfo sp{};
    sp.vertex_shader = skyVs;
    sp.fragment_shader = skyFs;
    sp.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    sp.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    sp.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    sp.depth_stencil_state.enable_depth_test = true;
    sp.depth_stencil_state.enable_depth_write = false;
    sp.depth_stencil_state.compare_op = SDL_GPU_COMPAREOP_GREATER_OR_EQUAL;
    sp.target_info.color_target_descriptions = &hdrTarget;
    sp.target_info.num_color_targets = 1;
    sp.target_info.depth_stencil_format = gpu.depthFormat();
    sp.target_info.has_depth_stencil_target = true;

    skyPipeline_ = SDL_CreateGPUGraphicsPipeline(dev, &sp);
    SDL_ReleaseGPUShader(dev, skyVs);
    SDL_ReleaseGPUShader(dev, skyFs);
    if (!skyPipeline_) {
        std::fprintf(stderr, "[sky] Failed to create skyPipeline: %s\n", SDL_GetError());
        return false;
    }

    // 2. BSC5 9,096 star field pipeline (additive over sky dome at depth == 0.0).
    SDL_GPUShader* starVs = loadEmbeddedShader(dev, {"shader/sky/Stars.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 1, 1});
    SDL_GPUShader* starFs = loadEmbeddedShader(dev, {"shader/sky/Stars.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 0, 0, 0, 1});
    if (!starVs || !starFs) {
        if (starVs) SDL_ReleaseGPUShader(dev, starVs);
        if (starFs) SDL_ReleaseGPUShader(dev, starFs);
        return false;
    }

    SDL_GPUColorTargetDescription starTarget{};
    starTarget.format = gpu.hdrFormat();
    starTarget.blend_state.enable_blend = true;
    starTarget.blend_state.src_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
    starTarget.blend_state.dst_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
    starTarget.blend_state.color_blend_op = SDL_GPU_BLENDOP_ADD;
    starTarget.blend_state.src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
    starTarget.blend_state.dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
    starTarget.blend_state.alpha_blend_op = SDL_GPU_BLENDOP_ADD;

    SDL_GPUGraphicsPipelineCreateInfo stp = sp;
    stp.vertex_shader = starVs;
    stp.fragment_shader = starFs;
    stp.target_info.color_target_descriptions = &starTarget;
    starPipeline_ = SDL_CreateGPUGraphicsPipeline(dev, &stp);
    SDL_ReleaseGPUShader(dev, starVs);
    SDL_ReleaseGPUShader(dev, starFs);
    if (!starPipeline_) {
        std::fprintf(stderr, "[sky] Failed to create starPipeline: %s\n", SDL_GetError());
        return false;
    }

    // 2b. 3D Volumetric OVATION Prime Aurora pipeline (additive on infinite far plane depth == 0.0).
    SDL_GPUShader* auVs = loadEmbeddedShader(dev, {"shader/sky/Aurora.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 0});
    SDL_GPUShader* auFs = loadEmbeddedShader(dev, {"shader/sky/Aurora.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 0, 0, 0, 2});
    if (!auVs || !auFs) {
        if (auVs) SDL_ReleaseGPUShader(dev, auVs);
        if (auFs) SDL_ReleaseGPUShader(dev, auFs);
        return false;
    }
    SDL_GPUGraphicsPipelineCreateInfo aup = stp;
    aup.vertex_shader = auVs;
    aup.fragment_shader = auFs;
    auroraPipeline_ = SDL_CreateGPUGraphicsPipeline(dev, &aup);
    SDL_ReleaseGPUShader(dev, auVs);
    SDL_ReleaseGPUShader(dev, auFs);
    if (!auroraPipeline_) {
        std::fprintf(stderr, "[sky] Failed to create auroraPipeline: %s\n", SDL_GetError());
        return false;
    }

    // 3. Load embedded 8K Milky Way (WebP) & Moon (JPG) directly from binary memory.
    milkyWayTex_ = loadEmbeddedTexture(dev, "assets/milkyway.webp", true);
    if (!milkyWayTex_) milkyWayTex_ = makeFallbackTexture(dev);
    moonTex_ = loadEmbeddedTexture(dev, "assets/moon.jpg", true);
    if (!moonTex_) moonTex_ = makeFallbackTexture(dev);

    // 4. Decode embedded Yale Bright Star Catalogue (9,096 J2000 stars) into GPU storage buffer.
    const ResourceView bsc = getResource("assets/bsc5.bin");
    if (!bsc.empty()) {
        const size_t count = bsc.size / 8;
        std::vector<StarGpuData> stars(count);
        constexpr double twoPi = 6.28318530717958647692;
        constexpr double halfPi = 1.57079632679489661923;
        for (size_t i = 0; i < count; ++i) {
            const uint8_t* p = bsc.data + i * 8;
            const double ra = (double(readU16LE(p)) / 65535.0) * twoPi;
            const double dec = (double(readI16LE(p + 2)) / 32767.0) * halfPi;
            const float vmag = float(readI16LE(p + 4)) * 0.01f;
            const float bv = float(readI16LE(p + 6)) * 0.01f;
            const double cd = std::cos(dec);
            const glm::vec3 dir(float(cd * std::cos(ra)), float(cd * std::sin(ra)), float(std::sin(dec)));
            const glm::vec3 col = bvToLinearRgb(bv);
            stars[i].dirAndMag = glm::vec4(dir, vmag);
            stars[i].colorAndSeed = glm::vec4(col, float((i * 131u) % 997u) * 0.0063f);
        }
        starCount_ = uint32_t(count);
        starBuffer_ = createBufferWithData(dev, SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
                                           stars.data(), uint32_t(stars.size() * sizeof(StarGpuData)));
    }
    return true;
}

void SkyRenderer::destroy(SDL_GPUDevice* device) {
    if (!device) return;
    if (skyPipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, skyPipeline_); skyPipeline_ = nullptr; }
    if (starPipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, starPipeline_); starPipeline_ = nullptr; }
    if (auroraPipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, auroraPipeline_); auroraPipeline_ = nullptr; }
    if (milkyWayTex_) { SDL_ReleaseGPUTexture(device, milkyWayTex_); milkyWayTex_ = nullptr; }
    if (moonTex_) { SDL_ReleaseGPUTexture(device, moonTex_); moonTex_ = nullptr; }
    if (starBuffer_) { SDL_ReleaseGPUBuffer(device, starBuffer_); starBuffer_ = nullptr; }
}

void SkyRenderer::draw(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass, const GpuContext& gpu,
                       const derivean::Frame& frame, const CameraMatrices& cam,
                       const SkyUniforms& sky, float pixelScale, float elapsedSec) {
    // 1. Sky dome + Sun + Moon + Milky Way
    SDL_BindGPUGraphicsPipeline(pass, skyPipeline_);
    SkyVertUniforms sv{cam.invViewProjRotOnly};
    SDL_PushGPUVertexUniformData(cmd, 0, &sv, sizeof(sv));
    SDL_PushGPUFragmentUniformData(cmd, 0, &sky, sizeof(sky));
    SDL_GPUTextureSamplerBinding tex[2] = {
        {milkyWayTex_, gpu.linearWrap()},
        {moonTex_, gpu.linearClamp()},
    };
    SDL_BindGPUFragmentSamplers(pass, 0, tex, 2);
    SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);

    // 2. 9,096 BSC5 Stars + 7 Standish Planets (skipped in plain mode or bright sea-level daylight sky)
    if (starBuffer_ && starCount_ > 0 && sky.sunDiscAndPlain.w < 0.5f &&
        (sky.skyAntiAndBright.w * sky.skyZenithAndScale.w) < 0.35f) {
        SDL_BindGPUGraphicsPipeline(pass, starPipeline_);
        StarVertUniforms stv{};
        stv.viewProj = cam.viewProjRotOnly;
        stv.viewportAndScale = glm::vec4(float(gpu.width()), float(gpu.height()), cam.tanHalfFovY, pixelScale);
        stv.j2000X = sky.j2000X;
        stv.j2000Y = sky.j2000Y;
        stv.j2000Z = sky.j2000Z;
        for (size_t p = 0; p < 7; ++p) {
            const auto& pl = frame.celestial.planets[p];
            const float len = float(std::sqrt(pl.dir[0] * pl.dir[0] + pl.dir[1] * pl.dir[1] + pl.dir[2] * pl.dir[2]));
            if (len > 1e-4f) {
                stv.planetDirMag[p] = glm::vec4(float(pl.dir[0]) / len, float(pl.dir[1]) / len, float(pl.dir[2]) / len, float(pl.magnitude));
                stv.planetColor[p] = glm::vec4(bvToLinearRgb(float(pl.bv)), float(starCount_));
            } else {
                stv.planetDirMag[p] = glm::vec4(0.0f, -1.0f, 0.0f, 99.0f);
                stv.planetColor[p] = glm::vec4(1.0f, 1.0f, 1.0f, float(starCount_));
            }
        }
        SDL_PushGPUVertexUniformData(cmd, 0, &stv, sizeof(stv));
        SDL_PushGPUFragmentUniformData(cmd, 0, &sky, sizeof(sky));
        SDL_BindGPUVertexStorageBuffers(pass, 0, &starBuffer_, 1);
        SDL_DrawGPUPrimitives(pass, (starCount_ + 7u) * 6u, 1, 0, 0);
    }

    // 3. 3D Volumetric OVATION Prime Aurora (1:1 port of AuroraVault.ts: dipole L-shell curtains 92..340 km).
    const auto& au = frame.celestial.aurora;
    const float skyBright = sky.skyAntiAndBright.w * sky.skyZenithAndScale.w;
    const float darkMask = std::clamp((0.30f - skyBright) / 0.27f, 0.0f, 1.0f);
    if (auroraPipeline_ && sky.sunDiscAndPlain.w < 0.5f && au.intensity > 0.01 && darkMask > 0.002f) {
        struct alignas(16) AuroraUniforms {
            glm::vec4 camRightAndLensX{};
            glm::vec4 camUpAndLensY{};
            glm::vec4 camForward{};
            glm::vec4 ecefEast{};
            glm::vec4 ecefUp{};
            glm::vec4 ecefSouth{};
            glm::vec4 eyeEcefNorm{};
            glm::vec4 dipoleNorth{};
            glm::vec4 sunEcef{};
            glm::vec4 ovalParams{};
            glm::vec4 chemTime{};
        } uAu{};

        uAu.camRightAndLensX = glm::vec4(cam.right, cam.tanHalfFovY * cam.aspect);
        uAu.camUpAndLensY = glm::vec4(cam.up, cam.tanHalfFovY);
        uAu.camForward = glm::vec4(cam.forward, 0.0f);
        const glm::vec3 eE(float(frame.sphere.east[0]), float(frame.sphere.east[1]), float(frame.sphere.east[2]));
        const glm::vec3 eU(float(frame.sphere.up[0]), float(frame.sphere.up[1]), float(frame.sphere.up[2]));
        const glm::vec3 eS(float(frame.sphere.south[0]), float(frame.sphere.south[1]), float(frame.sphere.south[2]));
        uAu.ecefEast = glm::vec4(eE, 0.0f);
        uAu.ecefUp = glm::vec4(eU, 0.0f);
        uAu.ecefSouth = glm::vec4(eS, 0.0f);
        const double invR = 1.0 / std::max(frame.sphere.radius, 1.0);
        uAu.eyeEcefNorm = glm::vec4(
            float(frame.sphere.ecefEye[0] * invR),
            float(frame.sphere.ecefEye[1] * invR),
            float(frame.sphere.ecefEye[2] * invR), 0.0f);
        uAu.dipoleNorth = glm::vec4(glm::normalize(glm::vec3(
            float(au.dipoleNorthEcef[0]), float(au.dipoleNorthEcef[1]), float(au.dipoleNorthEcef[2]))), 0.0f);
        const glm::vec3 sEnu(sky.sunDirAndEclipse.x, sky.sunDirAndEclipse.y, sky.sunDirAndEclipse.z);
        uAu.sunEcef = glm::vec4(glm::normalize(eE * sEnu.x + eU * sEnu.y + eS * sEnu.z), 0.0f);
        uAu.ovalParams = glm::vec4(float(au.ovalLatRad), float(au.ovalWidthRad), float(au.intensity), float(au.electronEnergyKeV));
        uAu.chemTime = glm::vec4(float(au.oxygenShare), float(au.nitrogenShare), elapsedSec, darkMask);

        SDL_BindGPUGraphicsPipeline(pass, auroraPipeline_);
        SDL_PushGPUFragmentUniformData(cmd, 0, &uAu, sizeof(uAu));
        SDL_PushGPUFragmentUniformData(cmd, 1, &sky, sizeof(sky));
        SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);
    }
}

} // namespace derivean::render
