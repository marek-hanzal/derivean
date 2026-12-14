#include "planet-archive/fn/ExactTime.hpp"
#include "planet-archive/constant/ArchiveLimits.hpp"
#include "planet-archive/fn/ArchiveNumbers.hpp"

namespace derivean::engine::planetArchive {
namespace {
using boost::multiprecision::cpp_int;
constexpr std::size_t integerLengthBytes = sizeof(std::uint32_t);

std::size_t magnitudeBytes(const cpp_int& magnitude) {
    return magnitude == 0 ? 1 : boost::multiprecision::msb(magnitude) / 8 + 1;
}

void appendMagnitude(std::vector<std::byte>& bytes, const cpp_int& magnitude, std::size_t length) {
    number::append(bytes, static_cast<std::uint32_t>(length));
    const auto offset = bytes.size();
    bytes.resize(offset + length);
    // Export fixed eight-bit chunks in little-endian order. See docs/planet-archive.md.
    boost::multiprecision::export_bits(magnitude, reinterpret_cast<unsigned char*>(bytes.data() + offset), 8, false);
}

std::expected<cpp_int, std::string> takeMagnitude(std::span<const std::byte>& bytes) {
    if (bytes.size() < integerLengthBytes) {
        return std::unexpected("Incomplete exact-time integer length");
    }
    const auto length = number::take<std::uint32_t>(bytes);
    if (length == 0 || length > bytes.size()) {
        return std::unexpected("Invalid exact-time integer length");
    }
    const auto magnitude = bytes.first(length);
    if (length > 1 && magnitude.back() == std::byte{0}) {
        return std::unexpected("Noncanonical exact-time integer");
    }
    cpp_int value;
    boost::multiprecision::import_bits(value, magnitude.data(), magnitude.data() + magnitude.size(), 8, false);
    bytes = bytes.subspan(length);
    return value;
}
} // namespace

std::expected<void, std::string> appendExactSeconds(std::vector<std::byte>& bytes,
                                                    const simulation::time::ExactSeconds& time) {
    const auto numerator = boost::multiprecision::numerator(time);
    const auto denominator = boost::multiprecision::denominator(time);
    if (numerator < 0) {
        return std::unexpected("Negative exact time");
    }
    const auto numeratorBytes = magnitudeBytes(numerator);
    const auto denominatorBytes = magnitudeBytes(denominator);
    const auto recordBytes = 2 * integerLengthBytes + numeratorBytes + denominatorBytes;
    if (bytes.size() > maximumArchiveBytes || recordBytes > maximumArchiveBytes - bytes.size()) {
        return std::unexpected("Exact time exceeds the archive size limit");
    }
    bytes.reserve(bytes.size() + recordBytes);
    appendMagnitude(bytes, numerator, numeratorBytes);
    appendMagnitude(bytes, denominator, denominatorBytes);
    return {};
}

std::expected<simulation::time::ExactSeconds, std::string> takeExactSeconds(std::span<const std::byte>& bytes) {
    auto remaining = bytes;
    const auto numerator = takeMagnitude(remaining);
    if (!numerator) {
        return std::unexpected(numerator.error());
    }
    const auto denominator = takeMagnitude(remaining);
    if (!denominator) {
        return std::unexpected(denominator.error());
    }
    if (*denominator == 0) {
        return std::unexpected("Zero exact-time denominator");
    }
    simulation::time::ExactSeconds time{*numerator, *denominator};
    if (boost::multiprecision::denominator(time) != *denominator) {
        return std::unexpected("Noncanonical exact-time rational");
    }
    bytes = remaining;
    return time;
}

} // namespace derivean::engine::planetArchive
