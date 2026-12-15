#include "planet-archive/fn/ExactTime.hpp"
#include "planet-archive/fn/ArchiveNumbers.hpp"

#include <bit>
#include <numeric>

namespace derivean::engine::planetArchive {

void appendExactTime(std::vector<std::byte>& bytes, const simulation::time::ExactSeconds& time) {
    number::append(bytes, std::bit_cast<std::uint64_t>(time.wholeSeconds));
    number::append(bytes, time.fractionalNumerator);
    number::append(bytes, time.fractionalDenominator);
}

std::expected<simulation::time::ExactSeconds, std::string> takeExactTime(std::span<const std::byte>& bytes) {
    if (bytes.size() < exactTimeRecordBytes) {
        return std::unexpected("Truncated exact time record");
    }
    const auto wholeSeconds = std::bit_cast<std::int64_t>(number::take<std::uint64_t>(bytes));
    const auto numerator = number::take<std::uint64_t>(bytes);
    const auto denominator = number::take<std::uint64_t>(bytes);
    if (denominator == 0U || numerator >= denominator || (numerator == 0U && denominator != 1U) ||
        (numerator > 0U && std::gcd(numerator, denominator) != 1U)) {
        return std::unexpected("Archived exact time fraction is not normalized");
    }
    return simulation::time::ExactSeconds::fromNormalized(wholeSeconds, numerator, denominator);
}

} // namespace derivean::engine::planetArchive
