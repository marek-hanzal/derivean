#include "local-socket/fn/CreateLocalSocketDirectory.hpp"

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

namespace derivean::render::localSocket {

std::filesystem::path createLocalSocketDirectory() {
#ifdef _WIN32
    // Protect both the directory and inherited socket permissions at creation.
    std::wstring localAppData(GetEnvironmentVariableW(L"LOCALAPPDATA", nullptr, 0), L'\0');
    const auto length =
        GetEnvironmentVariableW(L"LOCALAPPDATA", localAppData.data(), static_cast<DWORD>(localAppData.size()));
    if (length == 0 || length >= localAppData.size()) {
        return {};
    }
    localAppData.resize(length);
    HANDLE tokenHandle = nullptr;
    if (!OpenProcessToken(GetCurrentProcess(), TOKEN_QUERY, &tokenHandle)) {
        return {};
    }
    const std::unique_ptr<void, decltype(&CloseHandle)> processToken(tokenHandle, CloseHandle);
    DWORD requiredBytes = 0;
    GetTokenInformation(tokenHandle, TokenUser, nullptr, 0, &requiredBytes);
    std::vector<unsigned char> tokenInformation(requiredBytes);
    if (!GetTokenInformation(tokenHandle, TokenUser, tokenInformation.data(), requiredBytes, &requiredBytes)) {
        return {};
    }
    LPWSTR userIdentifier = nullptr;
    if (!ConvertSidToStringSidW(reinterpret_cast<TOKEN_USER*>(tokenInformation.data())->User.Sid, &userIdentifier)) {
        return {};
    }
    const std::unique_ptr<void, decltype(&LocalFree)> ownedUserIdentifier(userIdentifier, LocalFree);
    const auto permissions = std::wstring(L"D:P(A;OICI;FA;;;") + userIdentifier + L")";
    PSECURITY_DESCRIPTOR securityDescriptor = nullptr;
    if (!ConvertStringSecurityDescriptorToSecurityDescriptorW(permissions.c_str(), SDDL_REVISION_1, &securityDescriptor,
                                                              nullptr)) {
        return {};
    }
    const std::unique_ptr<void, decltype(&LocalFree)> ownedSecurity(securityDescriptor, LocalFree);
    SECURITY_ATTRIBUTES securityAttributes{sizeof(SECURITY_ATTRIBUTES), securityDescriptor, FALSE};
    const auto directoryPath =
        std::filesystem::path(localAppData) /
        (L"derivean-" + std::to_wstring(GetCurrentProcessId()) + L"-" + std::to_wstring(std::random_device{}()));
    if (CreateDirectoryW(directoryPath.c_str(), &securityAttributes)) {
        return directoryPath;
    }
#else
    std::string directoryPattern =
        "/tmp/derivean-" + std::to_string(geteuid()) + "-" + std::to_string(getpid()) + "-XXXXXX";
    if (mkdtemp(directoryPattern.data()) != nullptr) {
        return directoryPattern;
    }
#endif
    return {};
}

} // namespace derivean::render::localSocket
