package("derivean-webp-decoder")
    set_homepage("https://developers.google.com/speed/webp")
    set_description("Static WebP decoder for embedded render textures")
    set_license("BSD-3-Clause")
    set_urls("https://storage.googleapis.com/downloads.webmproject.org/releases/webp/libwebp-$(version).tar.gz")
    add_versions("1.6.0", "e4ab7009bf0629fd11982d4c2aa83964cf244cffba7347ecd39019a9e38c4564")
    add_deps("cmake")

    on_load(function (package)
        package:add("links", package:is_plat("windows") and "libwebpdecoder" or "webpdecoder")
    end)

    on_install("macosx", "windows", function (package)
        local configurations = {
            "-DBUILD_SHARED_LIBS=OFF", "-DWEBP_BUILD_ANIM_UTILS=OFF", "-DWEBP_BUILD_CWEBP=OFF",
            "-DWEBP_BUILD_DWEBP=OFF", "-DWEBP_BUILD_GIF2WEBP=OFF", "-DWEBP_BUILD_IMG2WEBP=OFF",
            "-DWEBP_BUILD_VWEBP=OFF", "-DWEBP_BUILD_WEBPINFO=OFF", "-DWEBP_BUILD_LIBWEBPMUX=OFF",
            "-DWEBP_BUILD_WEBPMUX=OFF", "-DWEBP_BUILD_EXTRAS=OFF",
        }
        import("package.tools.cmake").install(package, configurations)
    end)

    on_test(function (package)
        assert(package:has_cfuncs("WebPGetDecoderVersion", {includes = "webp/decode.h"}))
    end)
package_end()
