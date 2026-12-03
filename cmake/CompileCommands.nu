def windows-sdk [] {
    let query = (^reg.exe query r#'HKLM\SOFTWARE\Microsoft\Windows Kits\Installed Roots'# /v KitsRoot10 /reg:32 | complete)
    let root = ($query.stdout | parse --regex '(?m)^\s*KitsRoot10\s+REG_SZ[ \t]+(?<root>[^\r\n]+)' | get -o 0.root)
    if $root == null {
        error make {msg: 'Windows SDK not found. Install the Windows 10 or 11 SDK.'}
    }

    # Use the newest SDK with the desktop x64 libraries and tools installed.
    let lib = ($root | path join Lib)
    let version = if ($lib | path exists) {
        ls $lib | where type == dir | get name | path basename | sort --natural --reverse
        | where {|v|
            (($lib | path join $v um x64 kernel32.lib | path exists)
                and ($lib | path join $v ucrt x64 ucrt.lib | path exists)
                and ($root | path join bin $v x64 rc.exe | path exists))
        }
        | get -o 0
    }
    if $version == null {
        error make {msg: 'Windows SDK x64 libraries or tools not found. Install the desktop C++ SDK components.'}
    }
    {root: $root, version: $version}
}

def windows-toolchain [] {
    let vswhere = ($env.'ProgramFiles(x86)' | path join 'Microsoft Visual Studio' Installer vswhere.exe)
    let vs = if ($vswhere | path exists) {
        ^$vswhere -latest -products '*' -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath -utf8 | str trim
    }
    if ($vs | is-empty) {
        error make {msg: 'Install Visual Studio or Build Tools with the MSVC x64 tools.'}
    }

    let toolset = (open --raw ($vs | path join VC Auxiliary Build Microsoft.VCToolsVersion.default.txt) | str trim)
    let msvc = ($vs | path join VC Tools MSVC $toolset)
    let sdk = (windows-sdk)
    let sdk_include = ($sdk.root | path join Include $sdk.version)
    let sdk_lib = ($sdk.root | path join Lib $sdk.version)
    let sdk_includes = ([shared um ucrt winrt cppwinrt] | each {|dir| $sdk_include | path join $dir })
    let msvc_bin = ($msvc | path join bin Hostx64 x64)
    let sdk_bin = ($sdk.root | path join bin $sdk.version x64)
    let vs_cmake = ($vs | path join Common7 IDE CommonExtensions Microsoft CMake)
    {
        compiler: ($msvc_bin | path join cl.exe | str replace --all '\' '/')
        env: {
            PATH: ([$msvc_bin $sdk_bin] ++ $env.PATH ++ [($vs_cmake | path join Ninja) ($vs_cmake | path join CMake bin)])
            INCLUDE: ([($msvc | path join include)] ++ $sdk_includes | str join ';')
            LIB: ([($msvc | path join lib x64) ($sdk_lib | path join um x64) ($sdk_lib | path join ucrt x64)] | str join ';')
        }
    }
}

def export-compile-commands [compiler_flags: list<string>] {
    let build_dir = 'build/compile-db'
    ^cmake -S . -B $build_dir -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_EXPORT_COMPILE_COMMANDS=ON ...$compiler_flags
    ^cmake -E copy_if_different ($build_dir | path join compile_commands.json) build/compile_commands.json
}

if $nu.os-info.name == 'windows' {
    let toolchain = (windows-toolchain)
    # Git Bash can pass both spellings; child processes need a single PATH.
    hide-env -i PATH Path
    load-env $toolchain.env
    export-compile-commands [$"-DCMAKE_CXX_COMPILER:FILEPATH=($toolchain.compiler)"]
} else {
    export-compile-commands []
}
