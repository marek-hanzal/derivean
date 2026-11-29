#include "map/service/GlobeRenderer.hpp"
#include "sphere/fn/SphereQuery.hpp"
#include "voxel/constant/Materials.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::render {
namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr float kTanHalfFov = 0.46630766f; // ~50° orbital FOV

struct alignas(16) GlobeUniforms {
    glm::vec4 camPosAndDist{};
    glm::vec4 camRightAndFov{};
    glm::vec4 camUpAndWeather{};
    glm::vec4 camFwdAndTime{};
    glm::vec4 sunEcefAndLens{};
    glm::vec4 playerEcefAndRad{};
    glm::vec4 j2000EcefX{};
    glm::vec4 j2000EcefY{};
    glm::vec4 j2000EcefZ{};
};

void globeBasis(const GlobeView& view, glm::vec3& pos, glm::vec3& right, glm::vec3& up, glm::vec3& fwd) {
    const float cp = std::cos(view.pitch);
    const float sp = std::sin(view.pitch);
    const float cy = std::cos(view.yaw);
    const float sy = std::sin(view.yaw);
    const glm::vec3 dir(cp * cy, cp * sy, sp);
    pos = dir * std::clamp(view.distance, 1.32f, 5.5f);
    fwd = -glm::normalize(pos);
    const glm::vec3 worldZ(0.0f, 0.0f, 1.0f);
    right = glm::normalize(glm::cross(fwd, worldZ));
    up = glm::normalize(glm::cross(right, fwd));
}

} // namespace

bool GlobeRenderer::init(GpuContext& gpu) {
    SDL_GPUDevice* dev = gpu.device();
    SDL_GPUShader* vs = loadEmbeddedShader(dev, {"shader/map/Globe.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 0});
    SDL_GPUShader* fs = loadEmbeddedShader(dev, {"shader/map/Globe.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 3, 0, 0, 1});
    if (!vs || !fs) {
        if (vs) SDL_ReleaseGPUShader(dev, vs);
        if (fs) SDL_ReleaseGPUShader(dev, fs);
        return false;
    }

    SDL_GPUColorTargetDescription target{};
    target.format = gpu.swapchainFormat();

    SDL_GPUGraphicsPipelineCreateInfo info{};
    info.vertex_shader = vs;
    info.fragment_shader = fs;
    info.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    info.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    info.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    info.target_info.color_target_descriptions = &target;
    info.target_info.num_color_targets = 1;
    pipeline_ = SDL_CreateGPUGraphicsPipeline(dev, &info);
    SDL_ReleaseGPUShader(dev, vs);
    SDL_ReleaseGPUShader(dev, fs);
    if (!pipeline_) return false;

    const uint8_t fallbackPlanet[4] = {24, 62, 118, 0};
    planetAtlas_ = createTextureRgba8(dev, fallbackPlanet, 1, 1, true);
    const uint8_t fallbackWx[4] = {0, 0, 0, 0};
    weatherAtlas_ = createTextureRgba8(dev, fallbackWx, 1, 1, false);
    return true;
}

void GlobeRenderer::reset() {
    hasWeather_ = false;
}

void GlobeRenderer::destroy(SDL_GPUDevice* device) {
    if (!device) return;
    if (pipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, pipeline_); pipeline_ = nullptr; }
    if (planetAtlas_) { SDL_ReleaseGPUTexture(device, planetAtlas_); planetAtlas_ = nullptr; }
    if (weatherAtlas_) { SDL_ReleaseGPUTexture(device, weatherAtlas_); weatherAtlas_ = nullptr; }
}

void GlobeRenderer::bakePlanet(SDL_GPUDevice* device, const derivean::sim::SpherePlanet& planet) {
    if (!device) return;
    constexpr int W = 512;
    constexpr int H = 256;
    std::vector<uint8_t> rgba(size_t(W) * H * 4u, 255);
    const double sea = planet.seaLevel;

    int32_t hint = -1;
    for (int y = 0; y < H; ++y) {
        const double lat = (0.5 - (double(y) + 0.5) / double(H)) * kPi;
        const double cl = std::cos(lat);
        const double sl = std::sin(lat);
        for (int x = 0; x < W; ++x) {
            const double lon = ((double(x) + 0.5) / double(W) - 0.5) * 2.0 * kPi;
            const derivean::sim::Vec3 dir{cl * std::cos(lon), cl * std::sin(lon), sl};
            const auto col = derivean::sim::sampleSphereTerrain(planet, dir, &hint, 50000.0);

            uint8_t r = 20, g = 55, b = 110, landFlag = 0;
            if (col.oceanConnected && col.ground < sea) {
                const double depth = std::clamp((sea - col.ground) / 4500.0, 0.0, 1.0);
                r = uint8_t(std::lerp(24.0, 7.0, depth));
                g = uint8_t(std::lerp(88.0, 26.0, depth));
                b = uint8_t(std::lerp(138.0, 68.0, depth));
                landFlag = 0;
            } else {
                const auto& m = derivean::materialInfo(col.surface);
                const double elevBoost = std::clamp((col.ground - sea) / 4500.0, 0.0, 1.0);
                const double polarIce = std::clamp((std::abs(lat) * 180.0 / kPi - 68.0) / 14.0, 0.0, 1.0);
                double mr = double((m.color >> 16) & 0xFFu);
                double mg = double((m.color >> 8) & 0xFFu);
                double mb = double(m.color & 0xFFu);
                // Snow-capped peaks & polar ice sheets.
                const double snow = std::max(polarIce, std::clamp((elevBoost - 0.55) / 0.35, 0.0, 1.0));
                r = uint8_t(std::clamp(std::lerp(mr, 232.0, snow), 0.0, 255.0));
                g = uint8_t(std::clamp(std::lerp(mg, 238.0, snow), 0.0, 255.0));
                b = uint8_t(std::clamp(std::lerp(mb, 246.0, snow), 0.0, 255.0));
                landFlag = 255;
            }
            const size_t off = (size_t(y) * W + size_t(x)) * 4u;
            rgba[off + 0] = r;
            rgba[off + 1] = g;
            rgba[off + 2] = b;
            rgba[off + 3] = landFlag;
        }
    }

    SDL_GPUTexture* tex = createTextureRgba8(device, rgba.data(), W, H, true);
    if (tex) {
        if (planetAtlas_) SDL_ReleaseGPUTexture(device, planetAtlas_);
        planetAtlas_ = tex;
    }
}

void GlobeRenderer::syncWeather(SDL_GPUDevice* device, const derivean::GlobalWeatherMap& wx) {
    if (!device || wx.width <= 0 || wx.height <= 0 || wx.data.size() < size_t(wx.width) * size_t(wx.height) * 4u) return;
    SDL_GPUTexture* tex = createTextureRgba8(device, wx.data.data(), uint32_t(wx.width), uint32_t(wx.height), false);
    if (tex) {
        if (weatherAtlas_) SDL_ReleaseGPUTexture(device, weatherAtlas_);
        weatherAtlas_ = tex;
        hasWeather_ = true;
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

void GlobeRenderer::draw(SDL_GPUCommandBuffer* cmd, SDL_GPUTexture* swapchain, const GpuContext& gpu,
                         SDL_GPUTexture* sharedMilkyWay, const derivean::Frame& frame,
                         const GlobeView& view, float aspect, float elapsedSec) {
    glm::vec3 ro, right, up, fwd;
    globeBasis(view, ro, right, up, fwd);

    // Transform local ENU Sun direction into ECEF using the frame's orthonormal tangent anchor!
    const glm::vec3 east(float(frame.sphere.east[0]), float(frame.sphere.east[1]), float(frame.sphere.east[2]));
    const glm::vec3 upE(float(frame.sphere.up[0]), float(frame.sphere.up[1]), float(frame.sphere.up[2]));
    const glm::vec3 south(float(frame.sphere.south[0]), float(frame.sphere.south[1]), float(frame.sphere.south[2]));
    glm::vec3 sunEcef = east * float(frame.sun[0]) + upE * float(frame.sun[1]) + south * float(frame.sun[2]);
    if (glm::length(sunEcef) < 1e-4f) sunEcef = glm::vec3(1.0f, 0.0f, 0.0f);
    sunEcef = glm::normalize(sunEcef);

    glm::vec3 playerEcef(float(frame.sphere.ecefEye[0]), float(frame.sphere.ecefEye[1]), float(frame.sphere.ecefEye[2]));
    if (glm::length(playerEcef) > 1.0f) playerEcef = glm::normalize(playerEcef);
    else playerEcef = upE;

    GlobeUniforms gu{};
    gu.camPosAndDist = glm::vec4(ro, std::max(aspect, 0.25f));
    gu.camRightAndFov = glm::vec4(right, kTanHalfFov);
    gu.camUpAndWeather = glm::vec4(up, hasWeather_ ? 1.0f : 0.0f);
    gu.camFwdAndTime = glm::vec4(fwd, elapsedSec);
    gu.sunEcefAndLens = glm::vec4(sunEcef, 0.0f);
    gu.playerEcefAndRad = glm::vec4(playerEcef, 1.0f);
    gu.j2000EcefX = glm::vec4(float(frame.celestial.j2000EcefX[0]), float(frame.celestial.j2000EcefX[1]), float(frame.celestial.j2000EcefX[2]), 0.0f);
    gu.j2000EcefY = glm::vec4(float(frame.celestial.j2000EcefY[0]), float(frame.celestial.j2000EcefY[1]), float(frame.celestial.j2000EcefY[2]), 0.0f);
    gu.j2000EcefZ = glm::vec4(float(frame.celestial.j2000EcefZ[0]), float(frame.celestial.j2000EcefZ[1]), float(frame.celestial.j2000EcefZ[2]), 0.0f);

    SDL_GPUColorTargetInfo target{};
    target.texture = swapchain;
    target.load_op = SDL_GPU_LOADOP_DONT_CARE;
    target.store_op = SDL_GPU_STOREOP_STORE;

    SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(cmd, &target, 1, nullptr);
    SDL_BindGPUGraphicsPipeline(pass, pipeline_);
    SDL_PushGPUFragmentUniformData(cmd, 0, &gu, sizeof(gu));

    SDL_GPUTextureSamplerBinding tex[3] = {
        {planetAtlas_, gpu.linearWrap()},
        {weatherAtlas_, gpu.linearWrap()},
        {sharedMilkyWay ? sharedMilkyWay : weatherAtlas_, gpu.linearWrap()},
    };
    SDL_BindGPUFragmentSamplers(pass, 0, tex, 3);
    SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);
    SDL_EndGPURenderPass(pass);
}

} // namespace derivean::render
