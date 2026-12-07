# --------------------------------------------------------------------------- #
#    Install the planner of FastDownwardSolver, on Windows                    #
#                                                                             #
#    The counterpart of install_fast_downward.sh: Fast Downward, built from   #
#    its release by its own build.py with the compiler of Visual Studio, in   #
#    the prefix (C:\fast-downward by default). It is idempotent:              #
#                                                                             #
#        .\install_fast_downward.ps1 [-Prefix <dir>] [-Version <release>]     #
#                                    [-EnvFile <file>]                        #
#                                                                             #
#    It needs git and Python. It accepts the parameters common to the         #
#    installers of the modules of SMS++ (also -Jobs and -Backend, which it    #
#    does not use), throws on failure, writes the prefix (FASTDOWNWARD_ROOT)  #
#    and the directory of fast-downward.py (BINDIR) into the -EnvFile, and    #
#    does not change the PATH, which INSTALL.ps1 does from the -EnvFile. The  #
#    driver is run by Python, which FastDownwardSolver is told by             #
#    strFDPython, with strFDDriver the path of fast-downward.py.              #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Universita' di Pisa                             #
# --------------------------------------------------------------------------- #
param(
    [string]$Prefix = "C:\fast-downward",
    [string]$Version = "release-26.6.0",
    [int]$Jobs = 0,
    [string]$EnvFile = "",
    [string]$Backend = ""
)

# ----- BEGIN smspp installer helpers --------------------------------------- #
# The same in every tools/install_*.ps1 of the modules of SMS++, as the CI of #
# the umbrella checks: the version marker and the set-aside of an             #
# installation replaced. The common parameters are declared by param() at     #
# the top of each installer.                                                  #
# --------------------------------------------------------------------------- #

$ErrorActionPreference = "Stop"

# Whether the installation in $Root is not at the version $Version (or is not
# there at all): one made before this check has no .smspp-version, and it is
# taken as being at the version asked for
function Test-VersionDiffers
{
    param(
        [Parameter(Mandatory=$true)][string]$Root,
        [Parameter(Mandatory=$true)][string]$Version
    )

    if (-not (Test-Path $Root)) { return $true }
    $versionFile = Join-Path $Root ".smspp-version"
    if (-not (Test-Path $versionFile)) {
        Set-Content -Path $versionFile -Value $Version
        return $false
    }
    return ((Get-Content $versionFile -Raw).Trim() -ne $Version)
}

# Before an installation is made again, the old one is moved aside: it is
# removed once the new one is in place [see Set-InstalledVersion], and put
# back if the installation fails [see Restore-SetAside]
function Set-Aside
{
    param([Parameter(Mandatory=$true)][string]$Root)

    if (Test-Path $Root) {
        Remove-Item "$Root.old" -Recurse -Force -ErrorAction SilentlyContinue
        Move-Item -Path $Root -Destination "$Root.old"
    }
}

function Restore-SetAside
{
    param([Parameter(Mandatory=$true)][string]$Root)

    if (Test-Path "$Root.old") {
        Remove-Item $Root -Recurse -Force -ErrorAction SilentlyContinue
        Move-Item -Path "$Root.old" -Destination $Root
    }
}

# The version $Version of the installation just made in $Root, and the one
# it replaced removed
function Set-InstalledVersion
{
    param(
        [Parameter(Mandatory=$true)][string]$Root,
        [Parameter(Mandatory=$true)][string]$Version
    )

    if (Test-Path $Root) {
        Set-Content -Path (Join-Path $Root ".smspp-version") -Value $Version
    }
    Remove-Item "$Root.old" -Recurse -Force -ErrorAction SilentlyContinue
}

# Write KEY=VALUE into the env-file, if one is given: where the dependency
# is (<NAME>_ROOT), its libraries (LIBDIR) and its programs (BINDIR)
function Write-Env
{
    param([string]$Key, [string]$Value)

    if ($EnvFile) { Add-Content -Path $EnvFile -Value "$Key=$Value" }
}
# ----- END smspp installer helpers ----------------------------------------- #

if (Test-VersionDiffers -Root $Prefix -Version $Version) {
    Write-Host "Building Fast Downward $Version in $Prefix..."
    Set-Aside -Root $Prefix
    try {
        git clone --quiet --branch $Version https://github.com/aibasel/downward.git $Prefix
        if ($LASTEXITCODE -ne 0) { throw "the clone of Fast Downward failed" }
        # build.py builds with NMake, which needs the environment of the
        # compiler of Visual Studio: entered here, if cl is not there yet
        if (-not (Get-Command cl -ErrorAction SilentlyContinue)) {
            $vswhere = Join-Path ${env:ProgramFiles(x86)} "Microsoft Visual Studio\Installer\vswhere.exe"
            $vs = & $vswhere -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath
            if (-not $vs) { throw "no Visual Studio with the C++ tools" }
            Import-Module (Join-Path $vs "Common7\Tools\Microsoft.VisualStudio.DevShell.dll")
            Enter-VsDevShell -VsInstallPath $vs -SkipAutomaticLocation -DevCmdArguments "-arch=x64 -host_arch=x64" | Out-Null
        }
        Push-Location $Prefix
        python build.py release
        $built = $LASTEXITCODE
        Pop-Location
        if ($built -ne 0) { throw "the build of Fast Downward failed" }
        Set-InstalledVersion -Root $Prefix -Version $Version
    } catch {
        Restore-SetAside -Root $Prefix
        throw
    }
} else {
    Write-Host "Fast Downward $Version already built in $Prefix."
}
Write-Env FASTDOWNWARD_ROOT $Prefix
Write-Env BINDIR $Prefix
Write-Host "For FastDownwardSolver: strFDPython python, strFDDriver $Prefix\fast-downward.py"
