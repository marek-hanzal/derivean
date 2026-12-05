// Cohesive half-res GTAO+SSGI, volumetric cloud raymarch, temporal resolve, 2-cascade cloud shadows, half-res depth, tornado/fog, rainbow, ice halos & precipitation (~882 lines).
#include "atmosphere/service/AtmospherePass.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::render {
namespace {

struct alignas(16) CloudVertUniforms {
    glm::mat4 invViewProj{1.0f};
};

struct alignas(16) HalfDepthUniforms {
    glm::vec4 params{};
};

struct alignas(16) GtaoUniforms {
    glm::vec4 lensAndFull{};
    glm::vec4 halfAndRef{};
};

struct alignas(16) GtaoBlurUniforms {
    glm::vec4 params{};
};

struct alignas(16) CloudMarchUniforms {
    CloudSkyGpu sky{};
    glm::vec4 eyeRenderAndHaze{};
    glm::vec4 camForwardAndNear{};
    glm::vec4 screenAndFrame{};
    glm::vec4 auroraUnder{};
    glm::vec4 cloudFlashPos{};
    glm::vec4 tornadoVortex{};
    glm::vec4 skySide{};
    glm::vec4 skyAnti{};
    glm::vec4 groundAmbient{};
};

struct alignas(16) CloudResolveUniforms {
    glm::mat4 pastClip{1.0f};
    glm::vec4 pastMoved{};
    glm::vec4 eyeAndDatum{};
    glm::vec4 range0{};
    glm::vec4 range1{};
    glm::vec4 range2{};
    glm::vec4 sizesAndPersist{};
    glm::vec4 texelAndPersist{};
};

struct alignas(16) CloudShadowGenUniforms {
    CloudSkyGpu sky{};
    glm::vec4 place{};
    glm::vec4 sunDir{};
    glm::vec4 tornadoVortex{};
};

struct alignas(16) FogFragUniforms {
    glm::vec4 eyeWorldAndTime{};
    glm::vec4 eyeRenderAndRadius{};
    glm::vec4 fogParams{};
    glm::vec4 weatherParams{};
    glm::vec4 camForward{};
    glm::vec4 rainbowParams{};
};

struct alignas(16) PrecipUniforms {
    glm::mat4 viewProj{1.0f};
    glm::vec4 eyeAndTime{};
    glm::vec4 camRightAndBox{};
    glm::vec4 windAndRates{};
    glm::vec4 driftXZ{};
};

constexpr float kPersistence = 0.93f;
constexpr float kHazeDepth = 1.65f;

float sunThrough(float depth) {
    const float tau = depth * 1.35f;
    return 0.03f + 0.97f * (std::exp(-tau) * 0.86f + std::exp(-tau * 0.42f) * 0.14f);
}

glm::vec4 makeTornadoVortex(const derivean::Frame& frame, const CameraMatrices& cam, float elapsedSec) {
    const double s = frame.storm.tornadoStrength;
    if (s <= 0.01) return glm::vec4(0.0f);
    const float sign = (frame.storm.vorticity < 0.0) ? -1.0f : 1.0f;
    return glm::vec4(
        float(frame.storm.tornadoPos[0] - cam.renderOrigin[0]),
        elapsedSec,
        float(frame.storm.tornadoPos[2] - cam.renderOrigin[2]),
        float(s) * sign);
}

SDL_GPUGraphicsPipeline* buildFullscreenPipeline(SDL_GPUDevice* dev, const ShaderMeta& vsMeta,
                                                 const ShaderMeta& fsMeta, SDL_GPUTextureFormat fmt) {
    SDL_GPUShader* vs = loadEmbeddedShader(dev, vsMeta);
    SDL_GPUShader* fs = loadEmbeddedShader(dev, fsMeta);
    if (!vs || !fs) {
        if (vs) SDL_ReleaseGPUShader(dev, vs);
        if (fs) SDL_ReleaseGPUShader(dev, fs);
        return nullptr;
    }
    SDL_GPUColorTargetDescription target{};
    target.format = fmt;
    SDL_GPUGraphicsPipelineCreateInfo info{};
    info.vertex_shader = vs;
    info.fragment_shader = fs;
    info.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    info.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    info.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    info.target_info.color_target_descriptions = &target;
    info.target_info.num_color_targets = 1;
    SDL_GPUGraphicsPipeline* pipe = SDL_CreateGPUGraphicsPipeline(dev, &info);
    SDL_ReleaseGPUShader(dev, vs);
    SDL_ReleaseGPUShader(dev, fs);
    return pipe;
}

float smoothRange(float a, float b, float x) {
    const float t = std::clamp((x - a) / std::max(1e-6f, b - a), 0.0f, 1.0f);
    return t * t * (3.0f - 2.0f * t);
}

size_t cloudCellIdx(const CloudFieldCache& c, double x, double z) {
    const int cx = std::clamp(int(std::floor((x - c.originX) / c.cell)), 0, c.size - 1);
    const int cz = std::clamp(int(std::floor((z - c.originZ) / c.cell)), 0, c.size - 1);
    return size_t(cz) * size_t(c.size) + size_t(cx);
}

// Direct collimated solar transmittance through all 3 cloud bands at world (x, z) (DREV-027).
float directSunTransAt(const CloudFieldCache& c, double x, double z) {
    if (c.size <= 0 || c.b0Cover.empty()) return 1.0f;
    const size_t idx = cloudCellIdx(c, x, z);
    const auto at = [idx](const std::vector<float>& v) { return idx < v.size() ? v[idx] : 0.0f; };
    const float c0 = std::clamp(at(c.b0Cover), 0.0f, 1.0f);
    const float c1 = std::clamp(at(c.b1Cover), 0.0f, 1.0f);
    const float c2 = std::clamp(at(c.b2Cover), 0.0f, 1.0f);
    const float cover = 1.0f - (1.0f - c0) * (1.0f - c1) * (1.0f - c2);
    const float depth = at(c.b0Depth) + at(c.b1Depth) + at(c.b2Depth);
    const float effDepth = cover > 1e-4f ? (depth / cover) : 0.0f;
    return std::max(0.0f, 1.0f - cover * (1.0f - std::exp(-effDepth * 0.35f)));
}

std::optional<float> cloudBaseAt(const CloudFieldCache& c, double x, double z) {
    if (c.size <= 0 || c.b0Cover.empty() || c.b0Base.empty()) return std::nullopt;
    const size_t idx = cloudCellIdx(c, x, z);
    if (idx < c.b0Cover.size() && idx < c.b0Base.size() && c.b0Cover[idx] > 0.01f) return c.b0Base[idx];
    return std::nullopt;
}

} // namespace

bool AtmospherePass::init(GpuContext& gpu) {
    SDL_GPUDevice* dev = gpu.device();

    // Defer 3D cloud noise volume baking until the first non-globe world render frame so startup
    // on the interactive orbital globe avoids P-core contention and opens immediately.
    if (!field_.init(dev)) return false;

    shadowCascades_[0] = {14000.0f, 12.0, -1e9, glm::vec3(0.0f), glm::vec3(0.0f, 1.0f, 0.0f), 0.0};
    shadowCascades_[1] = {96000.0f, 24.0, -1e9, glm::vec3(0.0f), glm::vec3(0.0f, 1.0f, 0.0f), 0.0};

    halfDepthPipeline_ = buildFullscreenPipeline(
        dev,
        {"shader/post/Compose.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 0},
        {"shader/post/HalfDepth.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 1, 0, 0, 1},
        SDL_GPU_TEXTUREFORMAT_R32_FLOAT);
    gtaoPipeline_ = buildFullscreenPipeline(
        dev,
        {"shader/post/Compose.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 0},
        {"shader/post/GtaoSsgi.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 2, 0, 0, 1},
        gpu.hdrFormat());
    gtaoBlurPipeline_ = buildFullscreenPipeline(
        dev,
        {"shader/post/Compose.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 0},
        {"shader/post/GtaoBlur.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 2, 0, 0, 1},
        gpu.hdrFormat());
    cloudPipeline_ = buildFullscreenPipeline(
        dev,
        {"shader/clouds/Clouds.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 1},
        {"shader/clouds/Clouds.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 5, 0, 0, 2},
        gpu.hdrFormat());
    cloudResolvePipeline_ = buildFullscreenPipeline(
        dev,
        {"shader/clouds/Clouds.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 1},
        {"shader/clouds/Resolve.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 3, 0, 0, 1},
        gpu.hdrFormat());
    cloudShadowPipeline_ = buildFullscreenPipeline(
        dev,
        {"shader/post/Compose.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 0},
        {"shader/clouds/CloudShadow.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 4, 0, 0, 1},
        SDL_GPU_TEXTUREFORMAT_R8_UNORM);
    fogPipeline_ = buildFullscreenPipeline(
        dev,
        {"shader/post/Fog.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 1},
        {"shader/post/Fog.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 7, 0, 0, 3},
        gpu.hdrFormat());
    // Alpha-over premultiplied fog pipeline layered over Tornado.frag in gpu.fogColor():
    // out.rgb = fog.rgb + tor.rgb * fog.a; out.a = tor.a * fog.a (exact composition before Compose.frag).
    {
        SDL_GPUShader* fVs = loadEmbeddedShader(dev, {"shader/post/Fog.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 1});
        SDL_GPUShader* fFs = loadEmbeddedShader(dev, {"shader/post/Fog.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 7, 0, 0, 3});
        if (fVs && fFs) {
            SDL_GPUColorTargetDescription t{};
            t.format = gpu.hdrFormat();
            t.blend_state.enable_blend = true;
            t.blend_state.src_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
            t.blend_state.dst_color_blendfactor = SDL_GPU_BLENDFACTOR_SRC_ALPHA;
            t.blend_state.color_blend_op = SDL_GPU_BLENDOP_ADD;
            t.blend_state.src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ZERO;
            t.blend_state.dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_SRC_ALPHA;
            t.blend_state.alpha_blend_op = SDL_GPU_BLENDOP_ADD;
            SDL_GPUGraphicsPipelineCreateInfo info{};
            info.vertex_shader = fVs;
            info.fragment_shader = fFs;
            info.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
            info.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
            info.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
            info.target_info.color_target_descriptions = &t;
            info.target_info.num_color_targets = 1;
            fogBlendPipeline_ = SDL_CreateGPUGraphicsPipeline(dev, &info);
        }
        if (fVs) SDL_ReleaseGPUShader(dev, fVs);
        if (fFs) SDL_ReleaseGPUShader(dev, fFs);
    }
    if (!halfDepthPipeline_ || !gtaoPipeline_ || !gtaoBlurPipeline_ || !cloudPipeline_ ||
        !cloudResolvePipeline_ || !cloudShadowPipeline_ || !fogPipeline_ || !fogBlendPipeline_) {
        return false;
    }

    // Rain & Snow streaks pipeline (alpha-blended in main HDR+Depth pass).
    SDL_GPUShader* pVs = loadEmbeddedShader(dev, {"shader/fx/WeatherFx.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 1});
    SDL_GPUShader* pFs = loadEmbeddedShader(dev, {"shader/fx/WeatherFx.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 0, 0, 0, 1});
    if (!pVs || !pFs) {
        if (pVs) SDL_ReleaseGPUShader(dev, pVs);
        if (pFs) SDL_ReleaseGPUShader(dev, pFs);
        return false;
    }

    SDL_GPUColorTargetDescription blendTarget{};
    blendTarget.format = gpu.hdrFormat();
    blendTarget.blend_state.enable_blend = true;
    blendTarget.blend_state.src_color_blendfactor = SDL_GPU_BLENDFACTOR_SRC_ALPHA;
    blendTarget.blend_state.dst_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
    blendTarget.blend_state.color_blend_op = SDL_GPU_BLENDOP_ADD;
    blendTarget.blend_state.src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
    blendTarget.blend_state.dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
    blendTarget.blend_state.alpha_blend_op = SDL_GPU_BLENDOP_ADD;

    SDL_GPUGraphicsPipelineCreateInfo pp{};
    pp.vertex_shader = pVs;
    pp.fragment_shader = pFs;
    pp.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    pp.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    pp.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    pp.depth_stencil_state.enable_depth_test = true;
    pp.depth_stencil_state.enable_depth_write = false;
    pp.depth_stencil_state.compare_op = SDL_GPU_COMPAREOP_GREATER;
    pp.target_info.color_target_descriptions = &blendTarget;
    pp.target_info.num_color_targets = 1;
    pp.target_info.depth_stencil_format = gpu.depthFormat();
    pp.target_info.has_depth_stencil_target = true;
    precipPipeline_ = SDL_CreateGPUGraphicsPipeline(dev, &pp);
    SDL_ReleaseGPUShader(dev, pVs);
    SDL_ReleaseGPUShader(dev, pFs);
    return precipPipeline_ != nullptr;
}

bool AtmospherePass::ensureNoiseVolumes(SDL_GPUDevice* device) {
    if (noise_.shapes && noise_.details && noise_.levels) return true;
    if (!device || noiseVolumesAttempted_) return false;
    noiseVolumesAttempted_ = true;
    noise_ = createCloudNoiseVolumes(device);
    if (!(noise_.shapes && noise_.details && noise_.levels)) {
        destroyCloudNoiseVolumes(device, noise_);
        return false;
    }
    return true;
}

void AtmospherePass::reset() {
    field_.reset();
    cache_ = {};
    for (auto& c : shadowCascades_) {
        c.lastMs = -1e9;
        c.cloudDriftAccum = 0.0;
    }
    hasResolveSun_ = false;
    lastResolveSun_ = glm::vec3(0.0f, 1.0f, 0.0f);
    fogDrift_ = glm::dvec2(0.0, 0.0);
    rainDriftXZ_ = glm::dvec2(0.0, 0.0);
    snowDriftXZ_ = glm::dvec2(0.0, 0.0);
    hasFogCal_ = false;
    lastFogCalSec_ = 0.0;
    lastAtmoWallSec_ = -1.0;
    hasSmoothWx_ = false;
    smoothFogDensity_ = 0.0f;
    smoothFogHeight_ = 55.0f;
    smoothRainRate_ = 0.0f;
    smoothSnowRate_ = 0.0f;
    smoothWindX_ = 0.0f;
    smoothWindZ_ = 0.0f;
    cloudFrames_ = 0;
    cloudsActive_ = false;
}

void AtmospherePass::destroy(SDL_GPUDevice* device) {
    if (!device) return;
    auto rel = [&](SDL_GPUGraphicsPipeline*& p) {
        if (p) { SDL_ReleaseGPUGraphicsPipeline(device, p); p = nullptr; }
    };
    rel(halfDepthPipeline_);
    rel(gtaoPipeline_);
    rel(gtaoBlurPipeline_);
    rel(cloudPipeline_);
    rel(cloudResolvePipeline_);
    rel(cloudShadowPipeline_);
    rel(fogPipeline_);
    rel(fogBlendPipeline_);
    rel(precipPipeline_);
    field_.destroy(device);
    destroyCloudNoiseVolumes(device, noise_);
    noiseVolumesAttempted_ = false;
}

void AtmospherePass::syncCloudField(SDL_GPUDevice* device, SDL_GPUCopyPass* copy,
                                    const derivean::Frame& frame, const CameraMatrices& cam,
                                    float elapsedSec) {
    const double nowMs = double(elapsedSec) * 1000.0;
    if (frame.clouds && frame.clouds->field.size > 0) {
        const auto& cf = frame.clouds->field;
        cache_.size = cf.size;
        cache_.cell = std::max(cf.cell, 100.0);
        cache_.originX = frame.clouds->origin[0];
        cache_.originZ = frame.clouds->origin[1];
        cache_.b0Cover = cf.band[0].cover;
        cache_.b0Base = cf.band[0].base;
        cache_.b0Depth = cf.band[0].opticalDepth;
        cache_.b1Cover = cf.band[1].cover;
        cache_.b1Depth = cf.band[1].opticalDepth;
        cache_.b2Cover = cf.band[2].cover;
        cache_.b2Depth = cf.band[2].opticalDepth;
        cache_.rain = cf.rain;
    }
    field_.apply(frame, nowMs);
    cloudsActive_ = field_.update(device, copy, cam.renderOrigin, frame.eye, nowMs, currentSky_, overhead_);
}

void AtmospherePass::updateCloudShadows(SDL_GPUCommandBuffer* cmd, const GpuContext& gpu,
                                        const derivean::Frame& frame, const CameraMatrices& cam,
                                        const SkyUniforms& sky, float elapsedSec,
                                        ShadowFragUniforms& ioShadow) {
    const double nowMs = double(elapsedSec) * 1000.0;
    field_.fillSnowUniforms(cam.renderOrigin, frame.sphere.seaLevel, ioShadow.snowPlace, ioShadow.snowGrid);

    // Smooth presentation filtering for fog & precipitation rates (eliminates T42 step pops while keeping Frame::weather untouched).
    const double wallSec = double(elapsedSec);
    const double dtWallSec = (lastAtmoWallSec_ >= 0.0 && wallSec >= lastAtmoWallSec_)
        ? std::clamp(wallSec - lastAtmoWallSec_, 0.0, 0.25)
        : 0.0;
    lastAtmoWallSec_ = wallSec;

    const float humNow = float(std::clamp(frame.weather.humidity, 0.0, 1.0));
    const float rainFogNorm = float(std::clamp(frame.weather.rain / 6.0, 0.0, 1.0));
    const float mistDriveNow = std::clamp((humNow - 0.52f) / 0.42f, 0.0f, 1.0f);
    const float rawFogDensity = (mistDriveNow * mistDriveNow * 0.00055f) + rainFogNorm * 0.00042f;
    const float rawFogHeight = 55.0f + rainFogNorm * 65.0f;
    const float rawRainRate = float(std::clamp(frame.weather.rain / 4.5, 0.0, 1.0));
    const float rawSnowRate = float(std::clamp(frame.weather.snow / 2.5, 0.0, 1.0));
    const float rawWindX = float(frame.weather.windX);
    const float rawWindZ = float(frame.weather.windZ);
    if (!hasSmoothWx_ || frame.timeJumped || frame.sphere.recentered) {
        smoothFogDensity_ = rawFogDensity;
        smoothFogHeight_ = rawFogHeight;
        smoothRainRate_ = rawRainRate;
        smoothSnowRate_ = rawSnowRate;
        smoothWindX_ = rawWindX;
        smoothWindZ_ = rawWindZ;
        if (frame.timeJumped) {
            rainDriftXZ_ = glm::dvec2(0.0, 0.0);
            snowDriftXZ_ = glm::dvec2(0.0, 0.0);
        }
        hasSmoothWx_ = true;
    } else if (dtWallSec > 0.0) {
        const float wxAlpha = 1.0f - std::exp(-float(dtWallSec) / 0.45f);
        smoothFogDensity_ += (rawFogDensity - smoothFogDensity_) * wxAlpha;
        smoothFogHeight_ += (rawFogHeight - smoothFogHeight_) * wxAlpha;
        smoothRainRate_ += (rawRainRate - smoothRainRate_) * wxAlpha;
        smoothSnowRate_ += (rawSnowRate - smoothSnowRate_) * wxAlpha;
        smoothWindX_ += (rawWindX - smoothWindX_) * wxAlpha;
        smoothWindZ_ += (rawWindZ - smoothWindZ_) * wxAlpha;
    }
    if (dtWallSec > 0.0) {
        // Pre-integrate precipitation horizontal wind drift wrapped mod box span (32 m) — eliminates wind(t)*t teleports.
        constexpr double kPrecipSpan = 32.0;
        const auto wrapSpan = [](double v) { return v - std::floor(v / kPrecipSpan) * kPrecipSpan; };
        rainDriftXZ_.x = wrapSpan(rainDriftXZ_.x + double(smoothWindX_) * 0.25 * dtWallSec);
        rainDriftXZ_.y = wrapSpan(rainDriftXZ_.y + double(smoothWindZ_) * 0.25 * dtWallSec);
        snowDriftXZ_.x = wrapSpan(snowDriftXZ_.x + double(smoothWindX_) * 0.55 * dtWallSec);
        snowDriftXZ_.y = wrapSpan(snowDriftXZ_.y + double(smoothWindZ_) * 0.55 * dtWallSec);
    }

    // Incrementally integrate fog wind drift in simulation time (prevents wind(t)*t teleports when T42 updates wind).
    if (!hasFogCal_ || frame.timeJumped || frame.sphere.recentered) {
        lastFogCalSec_ = frame.calendar.seconds;
        hasFogCal_ = true;
        if (frame.timeJumped || frame.sphere.recentered) fogDrift_ = glm::dvec2(0.0, 0.0);
    } else {
        const double dSimSec = std::clamp(frame.calendar.seconds - lastFogCalSec_, -6.0, 6.0);
        lastFogCalSec_ = frame.calendar.seconds;
        fogDrift_.x += double(frame.weather.windX) * dSimSec * 0.35;
        fogDrift_.y += double(frame.weather.windZ) * dSimSec * 0.35;
        if (std::abs(fogDrift_.x) > 5e6) fogDrift_.x = 0.0;
        if (std::abs(fogDrift_.y) > 5e6) fogDrift_.y = 0.0;
    }

    if (frame.sphere.recentered || frame.timeJumped) {
        cloudFrames_ = 0;
        hasResolveSun_ = false;
        for (auto& c : shadowCascades_) {
            c.lastMs = -1e9;
            c.cloudDriftAccum = 0.0;
        }
    }

    const glm::vec3 sunDir(sky.sunDirAndEclipse.x, sky.sunDirAndEclipse.y, sky.sunDirAndEclipse.z);
    const glm::vec3 moonDir(sky.moonDirAndIllum.x, sky.moonDirAndIllum.y, sky.moonDirAndIllum.z);
    const float fallbackCov = float(std::clamp(frame.weather.cloudCover, 0.0, 1.0));
    const float sunCloudTrans = (sunDir.y > -0.02f)
        ? field_.slantTransmittance(frame.eye, sunDir, fallbackCov) : 0.0f;
    const float moonCloudTrans = (moonDir.y > 0.0f)
        ? field_.slantTransmittance(frame.eye, moonDir, fallbackCov) : 0.0f;
    const float auroraCloudTrans = field_.slantTransmittance(frame.eye, glm::vec3(0.0f, 1.0f, 0.0f), fallbackCov);
    const float overheadCov = cloudsActive_ ? std::clamp(overhead_.cover, 0.0f, 1.0f) : fallbackCov;
    ioShadow.cloudBeyond = glm::vec4(sunCloudTrans, moonCloudTrans, auroraCloudTrans, overheadCov);

    // Project 2-cascade cloud shadow maps along Sun down to discGate (-0.016), Moon on moonlit nights, or zenith on moonless aurora nights.
    const bool sunLit = cloudsActive_ && (sunDir.y > -0.016f) && (sky.sunDirAndEclipse.w < 0.98f)
        && (sky.sunDiscAndPlain.w < 0.5f);
    const bool moonLit = !sunLit && cloudsActive_ && (sunDir.y <= -0.02f) && (moonDir.y > 0.015f)
        && (sky.moonDirAndIllum.w > 0.04f) && (sky.moonSunwardAndUmbra.w < 0.92f) && (sky.sunDiscAndPlain.w < 0.5f);
    const bool auroraLit = !sunLit && !moonLit && cloudsActive_ && (sunDir.y <= -0.02f)
        && (sky.auroraParams.w > 0.02f) && (sky.sunDiscAndPlain.w < 0.5f);
    if (!sunLit && !moonLit && !auroraLit) {
        ioShadow.cloudPlace0 = glm::vec4(0.0f);
        ioShadow.cloudPlace1 = glm::vec4(0.0f);
        for (auto& c : shadowCascades_) {
            c.lastMs = -1e9;
            c.cloudDriftAccum = 0.0;
        }
        return;
    }

    if (!ensureNoiseVolumes(gpu.device())) {
        ioShadow.cloudPlace0 = glm::vec4(0.0f);
        ioShadow.cloudPlace1 = glm::vec4(0.0f);
        return;
    }

    const glm::vec3 activeLightDir = sunLit ? sunDir : (moonLit ? moonDir : glm::vec3(0.0f, 1.0f, 0.0f));
    const float groundY = float(frame.ground.value_or(frame.sphere.seaLevel));
    const glm::vec4 vortex = makeTornadoVortex(frame, cam, elapsedSec);

    SDL_GPUTextureSamplerBinding tex[4] = {
        {field_.bandsTexture(), gpu.nearestClamp()},
        {noise_.shapes, gpu.linearWrap()},
        {noise_.details, gpu.linearWrap()},
        {noise_.levels, gpu.linearClamp()},
    };

    for (int i = 0; i < CloudShadowCascadeCount; ++i) {
        auto& cas = shadowCascades_[size_t(i)];
        const double texel = double(cas.span) / double(CloudShadowSize);
        cas.cloudDriftAccum += field_.lastCloudMoveMeters();
        const glm::vec3 prevDir = (glm::length(cas.lastSun) > 1e-4f) ? glm::normalize(cas.lastSun) : glm::vec3(0.0f, 1.0f, 0.0f);
        const glm::vec3 nextDir = (glm::length(activeLightDir) > 1e-4f) ? glm::normalize(activeLightDir) : glm::vec3(0.0f, 1.0f, 0.0f);
        const float cosAng = std::clamp(glm::dot(prevDir, nextDir), -1.0f, 1.0f);
        const float angleThresh = (i == 0) ? 0.004f : 0.006f;
        const bool lightMoved = (cas.lastMs > -1e8) && (std::acos(cosAng) > angleThresh);
        const bool cloudMoved = (cas.lastMs > -1e8) && (cas.cloudDriftAccum >= 0.35 * texel);
        const double eyeDist = std::hypot(frame.eye[0] - double(cas.centre.x), frame.eye[2] - double(cas.centre.z));
        const bool eyeMoved = (cas.lastMs > -1e8) && (eyeDist > double(cas.span) * 0.15);
        if (cas.lastMs < -1e8 || lightMoved || cloudMoved || eyeMoved || (nowMs - cas.lastMs >= cas.refreshMs)) {
            cas.lastMs = nowMs;
            cas.lastSun = activeLightDir;
            cas.cloudDriftAccum = 0.0;
            cas.centre = glm::vec3(
                float(std::round(frame.eye[0] / texel) * texel),
                float(std::round(double(groundY) / 50.0) * 50.0),
                float(std::round(frame.eye[2] / texel) * texel));

            const glm::vec4 place(
                float(double(cas.centre.x) - cam.renderOrigin[0]),
                float(double(cas.centre.z) - cam.renderOrigin[2]),
                cas.span,
                float(double(cas.centre.y) - cam.renderOrigin[1]));

            SDL_GPUColorTargetInfo target{};
            target.texture = gpu.cloudShadowMap(i);
            target.load_op = SDL_GPU_LOADOP_DONT_CARE;
            target.store_op = SDL_GPU_STOREOP_STORE;

            SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(cmd, &target, 1, nullptr);
            SDL_BindGPUGraphicsPipeline(pass, cloudShadowPipeline_);
            CloudShadowGenUniforms gu{currentSky_, place, glm::vec4(activeLightDir, 0.0f), vortex};
            SDL_PushGPUFragmentUniformData(cmd, 0, &gu, sizeof(gu));
            SDL_BindGPUFragmentSamplers(pass, 0, tex, 4);
            SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);
            SDL_EndGPURenderPass(pass);
        }

        const glm::vec4 placed(
            float(double(cas.centre.x) - cam.renderOrigin[0]),
            float(double(cas.centre.z) - cam.renderOrigin[2]),
            cas.span,
            float(double(cas.centre.y) - cam.renderOrigin[1]));
        if (i == 0) ioShadow.cloudPlace0 = placed;
        else ioShadow.cloudPlace1 = placed;
    }
}

void AtmospherePass::drawOpaqueAo(SDL_GPUCommandBuffer* cmd, const GpuContext& gpu,
                                  const CameraMatrices& cam, const SkyUniforms& sky) {
    const uint32_t hw = gpu.halfWidth();
    const uint32_t hh = gpu.halfHeight();
    // 0a. Extract opaque half-res linear depth (R32F) from reversed-Z sceneDepth before water & precipitation.
    {
        SDL_GPUColorTargetInfo target{};
        target.texture = gpu.depthHalf();
        target.load_op = SDL_GPU_LOADOP_DONT_CARE;
        target.store_op = SDL_GPU_STOREOP_STORE;
        SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(cmd, &target, 1, nullptr);
        SDL_BindGPUGraphicsPipeline(pass, halfDepthPipeline_);
        HalfDepthUniforms hu{glm::vec4(float(gpu.width()), float(gpu.height()), cam.nearPlane, 0.0f)};
        SDL_PushGPUFragmentUniformData(cmd, 0, &hu, sizeof(hu));
        SDL_GPUTextureSamplerBinding dep{gpu.sceneDepth(), gpu.nearestClamp()};
        SDL_BindGPUFragmentSamplers(pass, 0, &dep, 1);
        SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);
        SDL_EndGPURenderPass(pass);
    }

    // 0b. Half-res GTAO + 1-bounce SSGI + 3x3 cross-bilateral denoise on clean opaque terrain (zero rain/snow SSGI flash).
    {
        const float refLum = std::max(0.2126f * sky.skyAmbientAndSea.x + 0.7152f * sky.skyAmbientAndSea.y + 0.0722f * sky.skyAmbientAndSea.z
                                    + (0.2126f * sky.sunLightAndExp.x + 0.7152f * sky.sunLightAndExp.y + 0.0722f * sky.sunLightAndExp.z) * std::max(sky.sunDirAndEclipse.y, 0.0f) * 0.4f,
                                      0.012f);
        SDL_GPUColorTargetInfo target{};
        target.texture = gpu.aoRaw();
        target.load_op = SDL_GPU_LOADOP_DONT_CARE;
        target.store_op = SDL_GPU_STOREOP_STORE;
        SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(cmd, &target, 1, nullptr);
        SDL_BindGPUGraphicsPipeline(pass, gtaoPipeline_);
        GtaoUniforms gu{};
        gu.lensAndFull = glm::vec4(cam.tanHalfFovY * cam.aspect, cam.tanHalfFovY, float(gpu.width()), float(gpu.height()));
        gu.halfAndRef = glm::vec4(float(hw), float(hh), refLum, 1e6f);
        SDL_PushGPUFragmentUniformData(cmd, 0, &gu, sizeof(gu));
        SDL_GPUTextureSamplerBinding tex[2] = {
            {gpu.depthHalf(), gpu.nearestClamp()},
            {gpu.hdrColor(), gpu.linearClamp()},
        };
        SDL_BindGPUFragmentSamplers(pass, 0, tex, 2);
        SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);
        SDL_EndGPURenderPass(pass);
    }
    {
        SDL_GPUColorTargetInfo target{};
        target.texture = gpu.aoBlur();
        target.load_op = SDL_GPU_LOADOP_DONT_CARE;
        target.store_op = SDL_GPU_STOREOP_STORE;
        SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(cmd, &target, 1, nullptr);
        SDL_BindGPUGraphicsPipeline(pass, gtaoBlurPipeline_);
        GtaoBlurUniforms bu{glm::vec4(float(hw), float(hh), 1e6f, 0.0f)};
        SDL_PushGPUFragmentUniformData(cmd, 0, &bu, sizeof(bu));
        SDL_GPUTextureSamplerBinding tex[2] = {
            {gpu.aoRaw(), gpu.linearClamp()},
            {gpu.depthHalf(), gpu.nearestClamp()},
        };
        SDL_BindGPUFragmentSamplers(pass, 0, tex, 2);
        SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);
        SDL_EndGPURenderPass(pass);
    }
}

void AtmospherePass::drawHalfResAtmosphere(SDL_GPUCommandBuffer* cmd, const GpuContext& gpu,
                                           const derivean::Frame& frame, const CameraMatrices& cam,
                                           const SkyUniforms& sky, const ShadowFragUniforms& shadowUniforms,
                                           const StormFxPass& stormFx, const VolcanicFlowPass& flows,
                                           float elapsedSec, bool refreshDepthHalf) {
    ++frameIdx_;
    const uint32_t fw = gpu.width();
    const uint32_t fh = gpu.height();
    const uint32_t hw = gpu.halfWidth();
    const uint32_t hh = gpu.halfHeight();
    // Reset temporal cloud history on ANY full-res or half-res resize (e.g. 1280->1281 recreates history textures; DREV-071).
    if (fw != lastFullW_ || fh != lastFullH_ || hw != lastHalfW_ || hh != lastHalfH_) {
        lastFullW_ = fw;
        lastFullH_ = fh;
        lastHalfW_ = hw;
        lastHalfH_ = hh;
        cloudFrames_ = 0;
    }

    // Refresh shared half-res linear depth after waterPass so clouds, fog & Compose bilateral upsample see the water surface.
    if (refreshDepthHalf) {
        SDL_GPUColorTargetInfo target{};
        target.texture = gpu.depthHalf();
        target.load_op = SDL_GPU_LOADOP_DONT_CARE;
        target.store_op = SDL_GPU_STOREOP_STORE;
        SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(cmd, &target, 1, nullptr);
        SDL_BindGPUGraphicsPipeline(pass, halfDepthPipeline_);
        HalfDepthUniforms hu{glm::vec4(float(gpu.width()), float(gpu.height()), cam.nearPlane, 0.0f)};
        SDL_PushGPUFragmentUniformData(cmd, 0, &hu, sizeof(hu));
        SDL_GPUTextureSamplerBinding dep{gpu.sceneDepth(), gpu.nearestClamp()};
        SDL_BindGPUFragmentSamplers(pass, 0, &dep, 1);
        SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);
        SDL_EndGPURenderPass(pass);
    }

    const bool hasNoise = ensureNoiseVolumes(gpu.device());

    // 1. Half-res 1:1 3D Volumetric Cloud Raymarch + Temporal Reprojection Resolve.
    if (cloudsActive_ && hasNoise) {
        const float sunElev = sky.sunDirAndEclipse.y;
        const float nightMix = std::clamp((0.04f - sunElev) / 0.14f, 0.0f, 1.0f);
        const float auStr = sky.auroraParams.w * nightMix;
        const glm::vec4 auroraUnder(0.10f, 0.72f, 0.42f, auStr * 0.45f);
        const glm::vec4 vortex = makeTornadoVortex(frame, cam, elapsedSec);

        // 1a. March into gpu.cloudColor().
        {
            SDL_GPUColorTargetInfo target{};
            target.texture = gpu.cloudColor();
            target.load_op = SDL_GPU_LOADOP_DONT_CARE;
            target.store_op = SDL_GPU_STOREOP_STORE;
            SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(cmd, &target, 1, nullptr);
            SDL_BindGPUGraphicsPipeline(pass, cloudPipeline_);

            CloudVertUniforms cv{cam.invViewProjRotOnly};
            CloudMarchUniforms cm{};
            cm.sky = currentSky_;
            const float hazeExt = kHazeDepth / std::max(sky.airHaze.w, 15000.0f);
            cm.eyeRenderAndHaze = glm::vec4(cam.eyeRender, hazeExt);
            cm.camForwardAndNear = glm::vec4(cam.forward, cam.nearPlane);
            cm.screenAndFrame = glm::vec4(float(hw), float(hh), float(frameIdx_ & 0xFFFFu), float(frame.sphere.seaLevel));
            cm.auroraUnder = auroraUnder;
            cm.cloudFlashPos = stormFx.lightningOutput().cloudFlashPos;
            cm.tornadoVortex = vortex;
            cm.skySide = glm::vec4(glm::vec3(sky.skySideAndTime), 0.0f);
            cm.skyAnti = glm::vec4(glm::vec3(sky.skyAntiAndBright), 0.0f);
            cm.groundAmbient = glm::vec4(glm::vec3(sky.groundLightAndVeil), 0.0f);

            SDL_PushGPUVertexUniformData(cmd, 0, &cv, sizeof(cv));
            SDL_PushGPUFragmentUniformData(cmd, 0, &cm, sizeof(cm));
            SDL_PushGPUFragmentUniformData(cmd, 1, &sky, sizeof(sky));

            SDL_GPUTextureSamplerBinding tex[5] = {
                {field_.bandsTexture(), gpu.nearestClamp()},
                {noise_.shapes, gpu.linearWrap()},
                {noise_.details, gpu.linearWrap()},
                {noise_.levels, gpu.linearClamp()},
                {gpu.depthHalf(), gpu.nearestClamp()},
            };
            SDL_BindGPUFragmentSamplers(pass, 0, tex, 5);
            SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);
            SDL_EndGPURenderPass(pass);
        }

        // 1b. Temporal reprojection resolve into ping-pong cloudHistory[nextIdx].
        {
            const glm::mat4 rotView(glm::mat3(cam.view));
            const glm::mat4 lensNow = cam.proj * rotView;
            const glm::mat4 usePast = (cloudFrames_ == 0) ? lensNow : pastClip_;
            const glm::vec4 dEye(
                float(frame.eye[0] - lastEyeWorld_[0]),
                float(frame.eye[1] - lastEyeWorld_[1]),
                float(frame.eye[2] - lastEyeWorld_[2]),
                0.0f);
            const glm::vec4 pastMoved = usePast * dEye;
            const glm::vec3 rawSun(sky.sunDirAndEclipse.x, sky.sunDirAndEclipse.y, sky.sunDirAndEclipse.z);
            const glm::vec3 curSun = (glm::length(rawSun) > 1e-4f) ? glm::normalize(rawSun) : glm::vec3(0.0f, 1.0f, 0.0f);
            float sunDeltaRad = 0.0f;
            if (hasResolveSun_) {
                sunDeltaRad = std::acos(std::clamp(glm::dot(lastResolveSun_, curSun), -1.0f, 1.0f));
            }
            const float moveFactor = smoothRange(3.0f, 35.0f, float(field_.lastCloudMoveMeters()));
            const float sunFactor = smoothRange(0.0015f, 0.012f, sunDeltaRad);
            // Combine adaptive timelapse motion reduction with bright lightning-flash persistence drop.
            const float motionPersist = kPersistence + (0.42f - kPersistence) * std::max(moveFactor, sunFactor);
            const float flashDrop = std::clamp(stormFx.lightningOutput().cloudFlashPos.w * 0.65f, 0.0f, 0.72f);
            const float persist = (cloudFrames_ == 0) ? 0.0f : (motionPersist * (1.0f - flashDrop));

            const int prevIdx = historyIdx_;
            const int nextIdx = 1 - historyIdx_;

            SDL_GPUColorTargetInfo target{};
            target.texture = gpu.cloudHistory(nextIdx);
            target.load_op = SDL_GPU_LOADOP_DONT_CARE;
            target.store_op = SDL_GPU_STOREOP_STORE;
            SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(cmd, &target, 1, nullptr);
            SDL_BindGPUGraphicsPipeline(pass, cloudResolvePipeline_);

            CloudVertUniforms cv{cam.invViewProjRotOnly};
            CloudResolveUniforms ru{};
            ru.pastClip = usePast;
            ru.pastMoved = pastMoved;
            ru.eyeAndDatum = glm::vec4(cam.eyeRender, currentSky_.steerDatum.z);
            ru.range0 = currentSky_.range[0];
            ru.range1 = currentSky_.range[1];
            ru.range2 = currentSky_.range[2];
            ru.sizesAndPersist = glm::vec4(float(hw), float(hh), float(gpu.width()), float(gpu.height()));
            ru.texelAndPersist = glm::vec4(1.0f / float(hw), 1.0f / float(hh), persist, 0.0f);

            SDL_PushGPUVertexUniformData(cmd, 0, &cv, sizeof(cv));
            SDL_PushGPUFragmentUniformData(cmd, 0, &ru, sizeof(ru));

            SDL_GPUTextureSamplerBinding tex[3] = {
                {gpu.cloudColor(), gpu.linearClamp()},
                {gpu.cloudHistory(prevIdx), gpu.linearClamp()},
                {gpu.depthHalf(), gpu.nearestClamp()},
            };
            SDL_BindGPUFragmentSamplers(pass, 0, tex, 3);
            SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);
            SDL_EndGPURenderPass(pass);

            historyIdx_ = nextIdx;
            pastClip_ = lensNow;
            lastEyeWorld_ = frame.eye;
            lastResolveSun_ = curSun;
            hasResolveSun_ = true;
            ++cloudFrames_;
        }
    } else {
        cloudFrames_ = 0;
        hasResolveSun_ = false;
    }

    // 2. Optional 3D Volumetric Supercell Tornado & Plinian Volcanic Eruption Column into half-res gpu.fogColor() (0 ms when inactive).
    const bool drewTornado = hasNoise && stormFx.drawTornado(
        cmd, gpu, frame, cam, sky, currentSky_, cloudsActive_, elapsedSec,
        field_.bandsTexture(), noise_.shapes, noise_.details, noise_.levels);
    const bool drewVolcano = hasNoise && stormFx.drawVolcanoPlume(
        cmd, gpu, cam, sky, currentSky_, cloudsActive_, elapsedSec, drewTornado,
        field_.bandsTexture(), noise_.shapes, noise_.details, noise_.levels, resolvedCloudsTexture(gpu));
    const bool drewCurrent = hasNoise && flows.drawCurrent(cmd, gpu, cam, sky, currentSky_, cloudsActive_,
                                                           drewTornado || drewVolcano, noise_.shapes, resolvedCloudsTexture(gpu), elapsedSec);
    const bool hasVolumetricFx = drewTornado || drewVolcano || drewCurrent;

    // 3. Half-res Heterogeneous Wispy Valley Fog & Rainbow pass (layered over tornado/volcano when active).
    {
        SDL_GPUColorTargetInfo target{};
        target.texture = gpu.fogColor();
        target.load_op = hasVolumetricFx ? SDL_GPU_LOADOP_LOAD : SDL_GPU_LOADOP_DONT_CARE;
        target.store_op = SDL_GPU_STOREOP_STORE;

        SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(cmd, &target, 1, nullptr);
        SDL_BindGPUGraphicsPipeline(pass, hasVolumetricFx ? fogBlendPipeline_ : fogPipeline_);

        CloudVertUniforms fv{cam.invViewProjRotOnly};
        const float hum = float(std::clamp(frame.weather.humidity, 0.0, 1.0));
        const float rainNorm = float(std::clamp(frame.weather.rain / 6.0, 0.0, 1.0));
        const float baseH = float(frame.ground.value_or(frame.sphere.seaLevel)) - 6.0f;

        // Physical rainbow gating (DREV-027; Met Office): direct sunlight MUST pierce behind the observer
        // (no overhead-gap fallback), and distance gating starts at the actual nearest rain curtain.
        const float cover = float(std::clamp(frame.weather.cloudCover, 0.0, 1.0));
        const bool hasCache = cache_.size > 0;
        const float sunY = sky.sunDirAndEclipse.y;
        const float sunHoriz = std::hypot(sky.sunDirAndEclipse.x, sky.sunDirAndEclipse.z);
        float sunPass = 1.0f;
        if (hasCache && sunHoriz > 0.02f) {
            const double pierce = std::min(22000.0, 1800.0 / std::max(double(sunY), 0.08));
            sunPass = directSunTransAt(
                cache_,
                frame.eye[0] + (double(sky.sunDirAndEclipse.x) / double(sunHoriz)) * pierce,
                frame.eye[2] + (double(sky.sunDirAndEclipse.z) / double(sunHoriz)) * pierce);
        } else {
            sunPass = std::max(0.0f, 1.0f - cover * 0.92f);
        }
        const float sunDirect = std::clamp((sunPass - 0.16f) / 0.52f, 0.0f, 1.0f);
        float distantRainMmH = 0.0f;
        float nearestDistM = 1e9f;
        if (hasCache && !cache_.rain.empty() && sunHoriz > 0.05f && sunY > 0.01f && sunY < 0.80f) {
            const double ax = -double(sky.sunDirAndEclipse.x) / double(sunHoriz);
            const double az = -double(sky.sunDirAndEclipse.z) / double(sunHoriz);
            for (const double distM : {2000.0, 5500.0, 11000.0, 18000.0}) {
                const size_t idx = cloudCellIdx(cache_, frame.eye[0] + ax * distM, frame.eye[2] + az * distM);
                if (idx >= cache_.rain.size()) continue;
                const float mmh = cache_.rain[idx] * 3600.0f;
                if (mmh > 0.05f && float(distM) < nearestDistM) nearestDistM = float(distM);
                if (mmh > distantRainMmH) distantRainMmH = mmh;
            }
        }
        const float localRainMmH = float(std::max(0.0, frame.weather.rain));
        const float effRainMmH = std::max(localRainMmH, distantRainMmH * 0.9f);
        const float rainCurtain = std::clamp(std::sqrt(effRainMmH / 3.8f), 0.0f, 1.0f);
        const float warmLiquid = std::clamp(float((frame.weather.temperature - 0.5) / 2.5), 0.0f, 1.0f);
        const float eyeAlt = float(std::max(0.0, frame.sphere.altitude));
        const float tropo = std::clamp((8500.0f - eyeAlt) / 2500.0f, 0.0f, 1.0f);
        const float rainbowStrength = rainCurtain * sunDirect * warmLiquid * tropo * (1.0f - float(frame.storm.dustStorm));
        const float rainStartDistM = localRainMmH > 0.05f ? 22.0f : (nearestDistM < 1e8f ? nearestDistM : 22.0f);

        FogFragUniforms ff{};
        ff.eyeWorldAndTime = glm::vec4(float(frame.eye[0]), float(frame.eye[1]), float(frame.eye[2]), elapsedSec);
        ff.eyeRenderAndRadius = glm::vec4(cam.eyeRender, float(frame.sphere.radius));
        ff.fogParams = glm::vec4(smoothFogDensity_, smoothFogHeight_, baseH, cam.nearPlane);
        ff.weatherParams = glm::vec4(rainNorm, hum, float(fogDrift_.x), float(fogDrift_.y));
        ff.camForward = glm::vec4(cam.forward, stormFx.lightningOutput().fogFlash);
        ff.rainbowParams = glm::vec4(rainbowStrength, rainStartDistM, 0.0f, 0.0f);

        SDL_PushGPUVertexUniformData(cmd, 0, &fv, sizeof(fv));
        SDL_PushGPUFragmentUniformData(cmd, 0, &ff, sizeof(ff));
        SDL_PushGPUFragmentUniformData(cmd, 1, &sky, sizeof(sky));
        SDL_PushGPUFragmentUniformData(cmd, 2, &shadowUniforms, sizeof(shadowUniforms));

        // Bind shared half-res linear depth + terrain/cloud shadows (DREV-042).
        SDL_GPUTextureSamplerBinding tex[7] = {
            {gpu.depthHalf(), gpu.nearestClamp()},
            {gpu.shadowMap(0), gpu.nearestClamp()},
            {gpu.shadowMap(1), gpu.nearestClamp()},
            {gpu.shadowMap(2), gpu.nearestClamp()},
            {gpu.shadowMap(3), gpu.nearestClamp()},
            {gpu.cloudShadowMap(0), gpu.linearClamp()},
            {gpu.cloudShadowMap(1), gpu.linearClamp()},
        };
        SDL_BindGPUFragmentSamplers(pass, 0, tex, 7);
        SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);
        SDL_EndGPURenderPass(pass);
    }
}

void AtmospherePass::drawPrecipitation(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass,
                                       const derivean::Frame& frame, const CameraMatrices& cam,
                                       const SkyUniforms& sky, float elapsedSec, float eyeDepth) {
    // Smooth underwater emergence fade (avoids binary blink when bobbing on waves) + Band 0 cloud-base ceiling (DREV-021).
    const float dryScale = 1.0f - smoothRange(-0.04f, 0.12f, eyeDepth);
    if (dryScale <= 0.005f) return;
    float altScale = 1.0f;
    const float eyeY = float(frame.eye[1]);
    if (const auto baseY = (cache_.size > 0) ? cloudBaseAt(cache_, frame.eye[0], frame.eye[2]) : std::nullopt) {
        altScale = 1.0f - smoothRange(*baseY - 95.0f, *baseY + 25.0f, eyeY);
    } else if (frame.ground) {
        const float agl = eyeY - float(*frame.ground);
        altScale = 1.0f - smoothRange(3200.0f, 4500.0f, agl);
    }
    const float rainRate = smoothRainRate_ * altScale * dryScale;
    const float snowRate = smoothSnowRate_ * altScale * dryScale;
    if (rainRate <= 0.005f && snowRate <= 0.005f) return;

    SDL_BindGPUGraphicsPipeline(pass, precipPipeline_);
    PrecipUniforms pu{};
    pu.viewProj = cam.viewProj;
    pu.eyeAndTime = glm::vec4(cam.eyeRender, elapsedSec);
    pu.camRightAndBox = glm::vec4(cam.right, 16.0f);
    pu.windAndRates = glm::vec4(smoothWindX_, smoothWindZ_, rainRate, snowRate);
    pu.driftXZ = glm::vec4(float(rainDriftXZ_.x), float(rainDriftXZ_.y),
                           float(snowDriftXZ_.x), float(snowDriftXZ_.y));

    SDL_PushGPUVertexUniformData(cmd, 0, &pu, sizeof(pu));
    SDL_PushGPUFragmentUniformData(cmd, 0, &sky, sizeof(sky));
    constexpr uint32_t kDropCount = 1600;
    SDL_DrawGPUPrimitives(pass, kDropCount * 6u, 1, 0, 0);
}

IceOpticsState AtmospherePass::iceOpticsFor(const derivean::Frame& frame, const SkyUniforms& sky) const {
    if (sky.sunDiscAndPlain.w > 0.5f) return {};
    const glm::vec3 sunDir(sky.sunDirAndEclipse.x, sky.sunDirAndEclipse.y, sky.sunDirAndEclipse.z);
    const glm::vec3 moonDir(sky.moonDirAndIllum.x, sky.moonDirAndIllum.y, sky.moonDirAndIllum.z);
    const bool useSun = sunDir.y > -0.02f;
    const bool useMoon = !useSun && moonDir.y > 0.04f && sky.moonDirAndIllum.w > 0.30f;
    if (!useSun && !useMoon) return {};

    const glm::vec3 lightDir = useSun ? sunDir : moonDir;
    float b2Cov = 0.0f;
    float b2Depth = 0.0f;
    float lowMidDepth = float(std::clamp(frame.weather.cloudCover, 0.0, 1.0)) * 2.5f;
    if (cache_.size > 0 && !cache_.b2Cover.empty()) {
        const size_t overIdx = cloudCellIdx(cache_, frame.eye[0], frame.eye[2]);
        const auto at = [](const std::vector<float>& v, size_t idx) { return idx < v.size() ? v[idx] : 0.0f; };
        float overCov = at(cache_.b2Cover, overIdx);
        float overTau = at(cache_.b2Depth, overIdx);
        float overLow = at(cache_.b0Depth, overIdx) + at(cache_.b1Depth, overIdx);

        const double horiz = std::hypot(double(lightDir.x), double(lightDir.z));
        if (horiz > 0.03) {
            const double reach = std::min(36000.0, 9000.0 / std::max(double(lightDir.y), 0.14));
            const size_t rayIdx = cloudCellIdx(
                cache_,
                frame.eye[0] + (double(lightDir.x) / horiz) * reach,
                frame.eye[2] + (double(lightDir.z) / horiz) * reach);
            b2Cov = 0.60f * at(cache_.b2Cover, rayIdx) + 0.40f * overCov;
            b2Depth = 0.60f * at(cache_.b2Depth, rayIdx) + 0.40f * overTau;
            lowMidDepth = 0.60f * (at(cache_.b0Depth, rayIdx) + at(cache_.b1Depth, rayIdx)) + 0.40f * overLow;
        } else {
            b2Cov = overCov;
            b2Depth = overTau;
            lowMidDepth = overLow;
        }
    }
    const double windSpd = std::hypot(frame.weather.windX, frame.weather.windZ);
    return computeIceOptics(
        b2Cov, b2Depth, lowMidDepth,
        frame.weather.temperature, frame.weather.humidity,
        frame.weather.snow, windSpd, frame.sphere.altitude);
}

} // namespace derivean::render
