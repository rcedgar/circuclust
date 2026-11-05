# Build circuclust with Visual Studio

Use this on Windows. The Linux Makefile in `src/` is a different build and is not the Windows path.

Project files:

- Solution: `src/circuclust.sln` (Debug|x64 and Release|x64 only)
- Project: `src/circuclust.vcxproj` (also has Win32 configs; do not use them)
- Toolset: `v143`
- OpenMP is already enabled in the project. No extra library flag.

Build **Release | x64**.

## Find MSBuild

`g++` is not required and may be absent. In PowerShell, `where` is `Where-Object`, so `where msbuild` does not search `PATH`.

```powershell
$vswhere = "${env:ProgramFiles(x86)}\Microsoft Visual Studio\Installer\vswhere.exe"
$msbuild = & $vswhere -latest -requires Microsoft.Component.MSBuild -find "MSBuild\**\Bin\MSBuild.exe" | Select-Object -First 1
```

`$msbuild` is the full path to `MSBuild.exe`. If `vswhere` is missing, or this prints nothing, the C++ workload is not installed. Install Visual Studio with the Desktop development with C++ workload and the MSVC v143 toolset. Do not retarget `PlatformToolset` in the vcxproj.

## Build

Run from the repo root:

```powershell
& $msbuild src\circuclust.sln /p:Configuration=Release /p:Platform=x64 /m /v:minimal
```

Building `src\circuclust.vcxproj` with the same properties is equivalent. The solution and the project both live in `src\`, so `$(SolutionDir)` is `src\`.

The executable is:

```text
src\x64\Release\circuclust.exe
```

For a debug build, use `/p:Configuration=Debug`. That configuration does not set `OutDir`; expect `src\x64\Debug\circuclust.exe`.

## Check

```powershell
src\x64\Release\circuclust.exe
```

A usage banner means the link succeeded. A one-thread cluster smoke test:

```powershell
src\x64\Release\circuclust.exe -cluster seqs.fa -id 0.9 -threads 1 -fastaout centroids.fa -tsvout hits.tsv
```

## Do not do this

- Do not create `c:\bat\svnversion.bat`. Each configuration sets `PreBuildEventUseInBuild` to false, so MSBuild skips that pre-build step. Turning the flag on makes the build fail when the bat file is absent.
- Do not build Win32. Those configs also define `CLARET=1`. The solution does not list them.
- Do not call `vcvars` unless you are invoking `cl` yourself. MSBuild does not need it.
