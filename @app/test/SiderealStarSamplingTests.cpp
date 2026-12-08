#include "GpuContractTests.hpp"

#include "VacuumSkyCapture.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <vector>

namespace derivean::application::test {
namespace {

// Invert the neutral-channel AgX curve after undoing the sRGB transfer. The fixed star
// tint and output quantization make this a radiance estimate, so the image check permits
// a small relative error. The tone mapper itself stays in the production GPU shader.
const auto neutralAgxRadianceByByte = [] {
    std::array<double, 256> radiance{};
    for (std::size_t channel = 1U; channel < radiance.size(); ++channel) {
        const double encoded = static_cast<double>(channel) / 255.0;
        const double displayLinear = encoded <= 0.04045 ? encoded / 12.92 : std::pow((encoded + 0.055) / 1.055, 2.4);
        const double displayedContrast = std::pow(displayLinear, 1.0 / 2.2);
        double lower = 0.0;
        double upper = 1.0;
        for (int refinement = 0; refinement < 24; ++refinement) {
            const double midpoint = (lower + upper) * 0.5;
            const double contrast =
                (((((15.5 * midpoint - 40.14) * midpoint + 31.96) * midpoint - 6.868) * midpoint
                + 0.4298) * midpoint + 0.1191) * midpoint - 0.00232;
            if (contrast < displayedContrast) lower = midpoint;
            else upper = midpoint;
        }
        radiance[channel] = std::exp2(-12.47393 + 16.5 * (lower + upper) * 0.5);
    }
    return radiance;
}();

double rectangularSolidAngle(double left, double top, double pixelWidth) {
    // Integrate the radial projection Jacobian 1 / (1 + x² + y²)^(3/2) over a rectangle
    // in the plane at unit depth. This uses a different evaluation from the shader's triangles.
    const auto primitive = [](double horizontal, double vertical) {
        return std::atan2(horizontal * vertical, std::sqrt(1.0 + horizontal * horizontal + vertical * vertical));
    };
    const double right = left + pixelWidth;
    const double bottom = top + pixelWidth;
    return primitive(right, bottom) - primitive(left, bottom) - primitive(right, top) + primitive(left, top);
}

double patchEstimatedFlux(
    const std::vector<std::uint8_t>& image, int imageSize, int column, int row, int radius,
    double pixelWidth, glm::vec2 shift, int& peak
) {
    const double halfImageWidth = 0.5 * imageSize * pixelWidth;
    double sum = 0.0;
    peak = 0;
    for (int sampleRow = row - radius; sampleRow <= row + radius; ++sampleRow) {
        for (int sampleColumn = column - radius; sampleColumn <= column + radius; ++sampleColumn) {
            const int red = image[(sampleRow * imageSize + sampleColumn) * 4];
            const double left = (static_cast<double>(sampleColumn) - shift.x) * pixelWidth - halfImageWidth;
            const double top = (static_cast<double>(sampleRow) - shift.y) * pixelWidth - halfImageWidth;
            sum += neutralAgxRadianceByByte[red] * rectangularSolidAngle(left, top, pixelWidth);
            peak = std::max(peak, red);
        }
    }
    return sum;
}

bool verifyStarRegions(VacuumSkyCapture& capture, int imageSize, glm::vec3 direction, bool acrossSeam) {
    constexpr std::array shifts{glm::vec2{0.0f, 0.0f}, glm::vec2{0.5f, 0.0f},
        glm::vec2{0.0f, 0.5f}, glm::vec2{0.5f, 0.5f}};
    std::array<std::vector<std::uint8_t>, shifts.size()> images;
    // Keep split contributions above the toe of the 8-bit display transform.
    constexpr float exposureScale = 4.0f;
    const double pixelWidth = 2.0 * std::tan(std::numbers::pi / 6.0) / imageSize;
    double milliseconds = 0.0;
    for (std::size_t sample = 0; sample < shifts.size(); ++sample) {
        if (!capture.render(direction, shifts[sample], &images[sample], milliseconds, exposureScale)) return false;
    }

    constexpr int radius = 3;
    const int firstColumn = acrossSeam ? imageSize / 2 - 12 : imageSize / 4;
    const int lastColumn = acrossSeam ? imageSize / 2 + 12 : imageSize * 3 / 4;
    int isolatedStars = 0;
    int starsLeftOfSeam = 0;
    int starsRightOfSeam = 0;
    int disappearedStars = 0;
    std::vector<double> retainedFractions;
    const int firstRow = acrossSeam ? 8 : imageSize / 4;
    const int lastRow = acrossSeam ? imageSize - 8 : imageSize * 3 / 4;
    for (int row = firstRow; row < lastRow; ++row) {
        for (int column = firstColumn; column < lastColumn; ++column) {
            const int center = images[0][(row * imageSize + column) * 4];
            if (center < (acrossSeam ? 12 : 20)) continue;
            bool localMaximum = true;
            for (int rowOffset = -radius; rowOffset <= radius && localMaximum; ++rowOffset) {
                for (int columnOffset = -radius; columnOffset <= radius; ++columnOffset) {
                    if (rowOffset == 0 && columnOffset == 0) continue;
                    const int nearby = images[0][((row + rowOffset) * imageSize + column + columnOffset) * 4];
                    localMaximum &= nearby < center;
                }
            }
            if (!localMaximum) continue;
            ++isolatedStars;
            if (column < imageSize / 2) ++starsLeftOfSeam;
            else ++starsRightOfSeam;
            double smallestLight = 1.0e6;
            double largestLight = 0.0;
            int minimumPeak = 255;
            for (std::size_t sample = 0; sample < images.size(); ++sample) {
                int peak = 0;
                const double light = patchEstimatedFlux(
                    images[sample], imageSize, column, row, radius, pixelWidth, shifts[sample], peak
                );
                smallestLight = std::min(smallestLight, light);
                largestLight = std::max(largestLight, light);
                minimumPeak = std::min(minimumPeak, peak);
            }
            if (center >= 20 && minimumPeak <= 5) ++disappearedStars;
            retainedFractions.push_back(smallestLight / largestLight);
        }
    }
    std::sort(retainedFractions.begin(), retainedFractions.end());
    const double median = retainedFractions.empty() ? 0.0 : retainedFractions[retainedFractions.size() / 2U];
    const bool seamCovered = !acrossSeam || (starsLeftOfSeam >= 2 && starsRightOfSeam >= 2);
    const bool passed = isolatedStars >= (acrossSeam ? 4 : 12) && seamCovered &&
        disappearedStars == 0 && median >= 0.88;
    std::printf(
        "[test-286] %d x %d %s: isolated=%d disappeared=%d median retained flux=%.3f (%s)\n",
        imageSize, imageSize, acrossSeam ? "cube seam" : "face interior", isolatedStars, disappearedStars, median,
        passed ? "PASS" : "FAIL"
    );
    return passed;
}

bool verifyAdjacentFaceContribution(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr std::uint32_t imageSize = 128U;
    VacuumSkyCapture capture{graphicsDevice};
    if (!capture.initialize(imageSize)) return false;

    // The seeded faint star in +Z cell (135, 112) lies 0.37 pixels right of the +X/+Z seam here.
    // The first projection places the center of pixel (64, 64) 0.03 pixels left of that seam,
    // where it still overlaps the star's profile. The second projection puts it beyond the support.
    const glm::vec3 seamDirection = glm::normalize(glm::vec3{0.6569369f, 0.3699563f, 0.6569369f});
    constexpr float exposureScale = 8.0f; // Keep the crossed contribution measurable in 8-bit output.
    constexpr std::size_t sample = 4U * (64U * imageSize + 64U);
    std::vector<std::uint8_t> image;
    double milliseconds = 0.0;
    if (!capture.render(seamDirection, {0.53f, 0.5f}, &image, milliseconds, exposureScale)) return false;
    const int acrossFace = image[sample];
    if (!capture.render(seamDirection, {1.5f, 0.5f}, &image, milliseconds, exposureScale)) return false;
    const int outsideSupport = image[sample];
    const bool passed = acrossFace >= 12 && outsideSupport <= 5;
    std::printf(
        "[test-286] +Z star sampled on +X face: crossed red=%d outside support=%d (%s)\n",
        acrossFace, outsideSupport, passed ? "PASS" : "FAIL"
    );
    return passed;
}

bool verifyProjectedStarFlux(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr int imageSize = 512;
    constexpr float fieldOfViewRadians = 62.0f * std::numbers::pi_v<float> / 180.0f;
    const double halfImageWidth = std::tan(0.5 * fieldOfViewRadians);
    const double pixelWidth = 2.0 * halfImageWidth / imageSize;
    VacuumSkyCapture capture{graphicsDevice, fieldOfViewRadians};
    if (!capture.initialize(imageSize)) return false;

    // Isolated bright star seeded in cell (26, 31) on +X. Use the same inertial direction in each view.
    const glm::dvec3 starDirection = glm::normalize(glm::dvec3{1.0, -0.0109166, 0.1296459});
    constexpr glm::dvec3 worldUp{0.0, 1.0, 0.0};
    const glm::dvec3 starRight = glm::normalize(glm::cross(starDirection, worldUp));
    const glm::dvec3 starUp = glm::cross(starRight, starDirection);
    const double edge = std::tan(28.933 * std::numbers::pi / 180.0);
    // The corner aim projects to approximately (0.56, 0.56) on the unit-depth plane with a level camera.
    const std::array cameraAimOffsets{glm::dvec2{0.0, 0.0}, glm::dvec2{edge, 0.0}, glm::dvec2{0.49, 0.62}};
    constexpr std::array positionNames{"center", "edge", "corner"};
    constexpr std::array phases{glm::vec2{0.0f, 0.0f}, glm::vec2{0.5f, 0.5f}};
    std::vector<std::uint8_t> image;
    double milliseconds = 0.0;
    double centerFlux = 0.0;
    bool passed = true;
    for (std::size_t position = 0; position < cameraAimOffsets.size(); ++position) {
        const glm::dvec2 aim = cameraAimOffsets[position];
        const glm::dvec3 forward = glm::normalize(starDirection - aim.x * starRight + aim.y * starUp);
        const glm::dvec3 right = glm::normalize(glm::cross(forward, worldUp));
        const glm::dvec3 down = glm::cross(forward, right);
        const double depth = glm::dot(starDirection, forward);
        const double planeX = glm::dot(starDirection, right) / depth;
        const double planeY = glm::dot(starDirection, down) / depth;
        for (const glm::vec2 phase : phases) {
            if (!capture.render(glm::vec3{forward}, phase, &image, milliseconds)) return false;
            const int centerColumn = static_cast<int>((planeX + halfImageWidth) / pixelWidth + phase.x);
            const int centerRow = static_cast<int>((planeY + halfImageWidth) / pixelWidth + phase.y);
            constexpr int patchRadius = 3;
            if (centerColumn < patchRadius || centerColumn >= imageSize - patchRadius ||
                centerRow < patchRadius || centerRow >= imageSize - patchRadius) return false;
            int peak = 0;
            const double flux = patchEstimatedFlux(
                image, imageSize, centerColumn, centerRow, patchRadius, pixelWidth, phase, peak
            );
            if (position == 0 && phase.x == 0.0f) centerFlux = flux;
            // The inverse of the quantized display transform only estimates linear red radiance.
            const double ratio = centerFlux > 0.0 ? flux / centerFlux : 0.0;
            const bool samplePassed = peak >= 40 && peak <= 245 && std::abs(ratio - 1.0) <= 0.05;
            passed &= samplePassed;
            std::printf(
                "[test-311] %s phase=%.1f off-axis=%.3f degrees: flux/center=%.5f peak=%d (%s)\n",
                positionNames[position], phase.x, std::acos(depth) * 180.0 / std::numbers::pi,
                ratio, peak, samplePassed ? "PASS" : "FAIL"
            );
        }
    }
    return passed;
}

} // namespace

bool verifySiderealStarSampling(const render::device::GraphicsDevice& graphicsDevice) {
    bool passed = verifyAdjacentFaceContribution(graphicsDevice);
    passed &= verifyProjectedStarFlux(graphicsDevice);
    for (const int imageSize : {256, 1024}) {
        VacuumSkyCapture capture{graphicsDevice};
        if (!capture.initialize(static_cast<std::uint32_t>(imageSize))) return false;
        passed &= verifyStarRegions(capture, imageSize, glm::vec3{1.0f, 0.0f, 0.0f}, false);
        passed &= verifyStarRegions(capture, imageSize, glm::normalize(glm::vec3{1.0f, 0.0f, 1.0f}), true);
        std::array<double, 9> timings{};
        for (double& milliseconds : timings) {
            if (!capture.render(glm::vec3{1.0f, 0.0f, 0.0f}, {}, nullptr, milliseconds)) return false;
        }
        std::sort(timings.begin(), timings.end());
        std::printf("[test-286] %d x %d sky-only median submit-to-fence %.3f ms\n", imageSize, imageSize, timings[4]);
    }
    return passed;
}

} // namespace derivean::application::test
