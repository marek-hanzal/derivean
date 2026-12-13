#include "world-balance/fn/Encoding.hpp"

namespace derivean::world {
namespace {

constexpr std::string_view balancePrefix = "2:";
constexpr std::string_view angularMomentumPrefix = "1:";
constexpr std::string_view digits = "0123456789abcdef";
constexpr unsigned countDigits = 32;

void appendCount(std::string& encoded, QuantityCount count) {
    const auto bits = static_cast<UnsignedCount>(count);
    for (unsigned index = countDigits; index > 0; --index) {
        encoded += digits[static_cast<unsigned>(bits >> (4u * (index - 1u))) & 15u];
    }
}

bool readCount(std::string_view& encoded, QuantityCount& count) {
    UnsignedCount bits{};
    for (char digit : encoded.substr(0, countDigits)) {
        const auto value = digits.find(digit);
        if (value == std::string_view::npos) {
            return false;
        }
        bits = (bits << 4u) | value;
    }
    encoded.remove_prefix(countDigits);
    count = static_cast<QuantityCount>(bits);
    return true;
}

} // namespace

std::string encodeCount(QuantityCount count) {
    std::string encoded;
    encoded.reserve(countDigits);
    appendCount(encoded, count);
    return encoded;
}

std::string encodeBalance(const MaterialBalance& balance) {
    std::string encoded(balancePrefix);
    encoded.reserve(balancePrefix.size() + 5 * countDigits);
    appendCount(encoded, balance.mass);
    appendCount(encoded, balance.internalEnergy);
    for (auto component : balance.momentum) {
        appendCount(encoded, component);
    }
    return encoded;
}

std::optional<MaterialBalance> decodeBalance(std::string_view encoded) {
    if (!encoded.starts_with(balancePrefix) || encoded.size() != balancePrefix.size() + 5 * countDigits) {
        return {};
    }
    encoded.remove_prefix(balancePrefix.size());
    MaterialBalance balance;
    if (!readCount(encoded, balance.mass) || !readCount(encoded, balance.internalEnergy)) {
        return {};
    }
    for (auto& component : balance.momentum) {
        if (!readCount(encoded, component)) {
            return {};
        }
    }
    return balance;
}

std::string encodeAngularMomentum(const AngularMomentum& momentum) {
    std::string encoded(angularMomentumPrefix);
    for (auto component : momentum.counts) {
        appendCount(encoded, component);
    }
    return encoded;
}

std::optional<AngularMomentum> decodeAngularMomentum(std::string_view encoded) {
    if (!encoded.starts_with(angularMomentumPrefix) ||
        encoded.size() != angularMomentumPrefix.size() + 3 * countDigits) {
        return {};
    }
    encoded.remove_prefix(angularMomentumPrefix.size());
    AngularMomentum momentum;
    for (auto& component : momentum.counts) {
        if (!readCount(encoded, component)) {
            return {};
        }
    }
    return momentum;
}
} // namespace derivean::world
