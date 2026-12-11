#include "mcp-socket/fn/CreateMcpDirectory.hpp"

#include <string>
#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <memory>
#include <random>
#include <vector>
#include <windows.h>

#include <sddl.h>
#else
#include <cstdlib>
#include <unistd.h>
#endif

namespace derivean::application {

std::filesystem::path createMcpDirectory() {
#ifdef _WIN32
    // Protect both the directory and inherited socket permissions at creation.
    std::wstring local(GetEnvironmentVariableW(L"LOCALAPPDATA", nullptr, 0), L'\0');
    const auto length = GetEnvironmentVariableW(L"LOCALAPPDATA", local.data(), static_cast<DWORD>(local.size()));
    if (length == 0 || length >= local.size()) {
        return {};
    }
    local.resize(length);
    HANDLE token = nullptr;
    if (!OpenProcessToken(GetCurrentProcess(), TOKEN_QUERY, &token)) {
        return {};
    }
    const std::unique_ptr<void, decltype(&CloseHandle)> processToken(token, CloseHandle);
    DWORD required = 0;
    GetTokenInformation(token, TokenUser, nullptr, 0, &required);
    std::vector<unsigned char> information(required);
    if (!GetTokenInformation(token, TokenUser, information.data(), required, &required)) {
        return {};
    }
    LPWSTR identifier = nullptr;
    if (!ConvertSidToStringSidW(reinterpret_cast<TOKEN_USER*>(information.data())->User.Sid, &identifier)) {
        return {};
    }
    const std::unique_ptr<void, decltype(&LocalFree)> user(identifier, LocalFree);
    const auto permissions = std::wstring(L"D:P(A;OICI;FA;;;") + identifier + L")";
    PSECURITY_DESCRIPTOR descriptor = nullptr;
    if (!ConvertStringSecurityDescriptorToSecurityDescriptorW(permissions.c_str(), SDDL_REVISION_1, &descriptor,
                                                              nullptr)) {
        return {};
    }
    const std::unique_ptr<void, decltype(&LocalFree)> security(descriptor, LocalFree);
    SECURITY_ATTRIBUTES attributes{sizeof(SECURITY_ATTRIBUTES), descriptor, FALSE};
    const auto directory = std::filesystem::path(local) / (L"derivean-" + std::to_wstring(GetCurrentProcessId()) +
                                                           L"-" + std::to_wstring(std::random_device{}()));
    if (CreateDirectoryW(directory.c_str(), &attributes)) {
        return directory;
    }
#else
    std::string pattern = "/tmp/derivean-" + std::to_string(geteuid()) + "-" + std::to_string(getpid()) + "-XXXXXX";
    if (mkdtemp(pattern.data())) {
        return pattern;
    }
#endif
    return {};
}

} // namespace derivean::application
