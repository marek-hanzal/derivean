#include "calendar/type/Clock.hpp"
#include "cubes/type/CubeBatch.hpp"
#include "input/type/InputState.hpp"
#include "map/service/GlobeRenderer.hpp"
#include "resource/fn/AppResources.hpp"
#include "resource/fn/Resources.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string_view>

namespace {

int gFailures = 0;

void expect(bool cond, const char* msg) {
    if (!cond) {
        std::fprintf(stderr, "FAIL: %s\n", msg);
        ++gFailures;
    }
}

void testEmbeddedResources() {
    using derivean::render::getResource;
    using derivean::app::getAppResource;

    const char* requiredShaders[] = {
        "shader/sky/Sky.vert", "shader/sky/Sky.frag",
        "shader/sky/Stars.vert", "shader/sky/Stars.frag",
        "shader/terrain/Cube.vert", "shader/terrain/Cube.frag",
        "shader/terrain/Shadow.vert", "shader/terrain/Shadow.frag",
        "shader/water/Water.vert", "shader/water/Water.frag",
        "shader/clouds/Clouds.vert", "shader/clouds/Clouds.frag",
        "shader/post/Fog.vert", "shader/post/Fog.frag",
        "shader/fx/WeatherFx.vert", "shader/fx/WeatherFx.frag",
        "shader/map/Globe.vert", "shader/map/Globe.frag",
        "shader/post/Compose.vert", "shader/post/Compose.frag",
        "shader/ui/RmlUi.vert", "shader/ui/RmlUi.frag",
    };
    for (const char* s : requiredShaders) {
        expect(!getResource(s).empty(), s);
    }

    const auto bsc = getResource("assets/bsc5.bin");
    expect(bsc.size == 72768, "bsc5.bin must hold exact 9,096 8-byte stars (72,768 bytes)");
    expect(getResource("assets/moon.jpg").size > 10000, "moon.jpg embedded");
    expect(getResource("assets/milkyway.webp").size > 1000000, "milkyway.webp embedded");

    expect(getAppResource("fonts/Inter.ttf").size > 10000, "Inter.ttf embedded");
    expect(getAppResource("fonts/JetBrainsMono-Medium.ttf").size > 10000, "JetBrainsMono-Medium.ttf embedded");
    expect(!getAppResource("ui/hud.rml").empty(), "hud.rml embedded");
    expect(!getAppResource("ui/hud.rcss").empty(), "hud.rcss embedded");
}

void testGregorianCalendar() {
    derivean::Frame f{};
    f.calendarEpoch = 2451545.0; // 2000-01-01 12:00 UTC
    f.solarDay = 86400.0;
    f.calendar.seconds = 0.0;
    f.sphere.longitude = 0.0;

    const auto c0 = derivean::app::formatWorldClock(f);
    expect(c0.year == 2000 && c0.month == 1 && c0.day == 1 && c0.hour == 12 && c0.minute == 0,
           "J2000 epoch must format to 2000-01-01 12:00 UTC");

    // 2000 is a 400-year leap year: +59 days from Jan 1 -> Feb 29, 2000!
    f.calendar.seconds = 59.0 * 86400.0;
    const auto cLeap = derivean::app::formatWorldClock(f);
    expect(cLeap.year == 2000 && cLeap.month == 2 && cLeap.day == 29, "2000-02-29 leap day");

    // Date line rollover at +180° (+12h from 2000-01-01 18:00 UTC -> 2000-01-02 06:00 UTC+12).
    f.calendar.seconds = 6.0 * 3600.0; // 18:00 UTC
    f.sphere.longitude = 3.14159265358979323846;
    const auto cDl = derivean::app::formatWorldClock(f);
    expect(cDl.year == 2000 && cDl.month == 1 && cDl.day == 2 && cDl.hour == 6 && cDl.utcOffsetHours == 12,
           "Date line UTC+12 rollover");
}

void testPackAndShiftFaces() {
    derivean::FaceMesh raw = {
        1, 1, 10, 4, 6, 8, 12, 5, 0x3A
    };
    std::vector<derivean::render::PackedFace> packed;
    derivean::render::packEngineFaces(raw, 3, {-100, -50, 200}, 128, packed);
    expect(packed.size() == 1, "one packed face emitted");
    const auto& f = packed[0];
    expect(((f.w3 >> 3) & 15u) == 3u, "level preserved");
    expect(((f.w3 >> 7) & 255u) == 128u, "rise preserved");
    expect(((f.w2 >> 16) & 255u) == 5u, "material preserved");
    expect(((f.w2 >> 24) & 255u) == 0x3Au, "occlusion preserved");

    // Shift by (+10, +20, -30) and verify signed plane/lowU/lowV update accurately (axis=1: plane=y, lowU=z, lowV=x).
    derivean::render::shiftPackedFaces(packed, {10, 20, -30});
    auto sext = [](uint32_t v) -> int32_t { return (v & 0x8000u) ? int32_t(v | 0xFFFF0000u) : int32_t(v & 0xFFFFu); };
    expect(sext(packed[0].w0 & 0xFFFFu) == (10 - 50 + 20), "shifted Y plane");
    expect(sext((packed[0].w0 >> 16) & 0xFFFFu) == (4 + 200 - 30), "shifted Z lowU");
    expect(sext(packed[0].w1 & 0xFFFFu) == (6 - 100 + 10), "shifted X lowV");
}

void testGlobeRaycast() {
    derivean::render::GlobeView view{0.0f, 0.0f, 3.0f};
    const auto center = derivean::render::GlobeRenderer::raycast(0.5f, 0.5f, 16.0f / 9.0f, view);
    expect(center.has_value(), "center ray hits globe");
    if (center) {
        expect(std::abs(center->x - 1.0) < 1e-4 && std::abs(center->y) < 1e-4 && std::abs(center->z) < 1e-4,
               "center hit at yaw=0 pitch=0 lands on (+1, 0, 0)");
    }
    const auto miss = derivean::render::GlobeRenderer::raycast(0.02f, 0.02f, 16.0f / 9.0f, view);
    expect(!miss.has_value(), "corner space click misses globe");
}

void testPolarParallelTransport() {
    // Rotating the tangent ENU basis by +90° around +Up must preserve the exact ECEF forward vector (DREV-034).
    const derivean::Position e0{1.0, 0.0, 0.0};
    const derivean::Position s0{0.0, 1.0, 0.0};
    const derivean::Position e1{0.0, 1.0, 0.0};
    const derivean::Position s1{-1.0, 0.0, 0.0};
    const float y = derivean::app::reprojectYaw(0.35f, e0, s0, e1, s1);
    const double fx0 = -std::sin(0.35) * e0[0] - std::cos(0.35) * s0[0];
    const double fy0 = -std::sin(0.35) * e0[1] - std::cos(0.35) * s0[1];
    const double fx1 = -std::sin(double(y)) * e1[0] - std::cos(double(y)) * s1[0];
    const double fy1 = -std::sin(double(y)) * e1[1] - std::cos(double(y)) * s1[1];
    expect(std::abs(fx0 - fx1) < 1e-4 && std::abs(fy0 - fy1) < 1e-4,
           "reprojectYaw preserves ECEF forward across 90 deg basis rotation");
}

} // namespace

int main() {
    testEmbeddedResources();
    testGregorianCalendar();
    testPackAndShiftFaces();
    testGlobeRaycast();
    testPolarParallelTransport();
    if (gFailures == 0) {
        std::printf("All DeRivean native C++20 tests PASSED (5 suites, 0 failures).\n");
        return 0;
    }
    std::fprintf(stderr, "%d test assertions FAILED.\n", gFailures);
    return 1;
}
