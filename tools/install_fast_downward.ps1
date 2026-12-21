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
    [string]$Version = "",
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

# ----- BEGIN smspp deps helpers -------------------------------------------- #
# The same in INSTALL.ps1 and in every tools/install_*.ps1 of the modules of  #
# SMS++, as the CI of the umbrella checks: the version and the file of a      #
# dependency, read from deps.tsv of the umbrella [see its head].              #
# --------------------------------------------------------------------------- #

# deps.tsv: $env:SMSPP_DEPS, the one of the checkout that this script is in,
# or the one of the develop of the umbrella, downloaded
$script:SmsppDeps = $env:SMSPP_DEPS
if (-not $script:SmsppDeps -or -not (Test-Path $script:SmsppDeps)) {
    $script:SmsppDeps = $null
    if ($PSScriptRoot) {
        foreach ($f in (Join-Path $PSScriptRoot "deps.tsv"),
                       (Join-Path $PSScriptRoot "..\..\deps.tsv")) {
            if (Test-Path $f) {
                $script:SmsppDeps = (Resolve-Path $f).Path
                break
            }
        }
    }
    if (-not $script:SmsppDeps) {
        $f = Join-Path ([System.IO.Path]::GetTempPath()) "smspp-deps.tsv"
        try {
            Invoke-WebRequest -UseBasicParsing -OutFile $f -Uri `
                "https://gitlab.com/smspp/smspp-project/-/raw/develop/deps.tsv"
            $script:SmsppDeps = $f
        } catch {
        }
    }
    if ($script:SmsppDeps) { $env:SMSPP_DEPS = $script:SmsppDeps }
}

# The field $Field (name, kind, source, tag, cap, fallback, linux, macos or
# windows) of the record $Name of deps.tsv, "" if it is "-"
function Get-DepField
{
    param([string]$Name, [string]$Field)

    $cols = @{ name = 0; kind = 1; source = 2; tag = 3; cap = 4;
               fallback = 5; linux = 6; macos = 7; windows = 8 }
    if (-not $script:SmsppDeps) { return "" }
    $text = (Get-Content -Raw $script:SmsppDeps) -replace '\\\r?\n\s*', ' '
    foreach ($line in $text -split '\r?\n') {
        $f = $line.Trim() -split '\s+'
        if ($f[0] -eq $Name) {
            $i = $cols[$Field]
            if (($i -lt $f.Count) -and ($f[$i] -ne '-')) { return $f[$i] }
            return ""
        }
    }
    return ""
}

# The template $Template of the record $Name for the version $Version, with
# the other {<key>} given by $Extra [see deps.tsv]
function Expand-DepTemplate
{
    param([string]$Name, [string]$Template, [string]$Version = "",
          [hashtable]$Extra = @{})

    $re = Get-DepField $Name tag
    $tag = $Version
    if ($re -and $Version) {
        $t = $re.TrimStart('^').TrimEnd('$')
        $tag = $t.Substring(0, $t.IndexOf('(')) + $Version +
               $t.Substring($t.IndexOf(')') + 1)
        $tag = $tag.Replace('\', '')
    }
    $s = $Template.Replace('{v}', $Version).Replace('{tag}', $tag)
    $s = $s.Replace('{cap}', (Get-DepField $Name cap))
    $s = $s.Replace('{vnodot}', $Version.Replace('.', ''))
    foreach ($k in $Extra.Keys) { $s = $s.Replace("{$k}", "$($Extra[$k])") }
    while ($s -match '\{([a-z0-9-]+)\}') {
        $key = $Matches[1]
        $s = $s.Replace("{$key}", (Get-DepField $key source))
    }
    return $s
}

# The repository or the address of the record $Name
function Get-DepSource
{
    param([string]$Name)

    return (Expand-DepTemplate $Name (Get-DepField $Name source))
}

# The address of the file of the record $Name at the version $Version for
# Windows, with the {<key>} given by $Extra
function Get-DepUrl
{
    param([string]$Name, [string]$Version, [hashtable]$Extra = @{})

    $t = Get-DepField $Name windows
    if (-not $t) { return "" }
    return (Expand-DepTemplate $Name $t $Version $Extra)
}

# Whether the address $Url answers
function Test-DepAnswers
{
    param([string]$Url)

    try {
        Invoke-WebRequest -UseBasicParsing -Method Head -TimeoutSec 60 `
            -Uri $Url | Out-Null
        return $true
    } catch {
        return $false
    }
}

# The version of the record $Name to install: the latest [see deps.tsv], or
# its fallback if the latest cannot be read or has no file for Windows; $Extra
# are the {<key>} of its file, and $Cap, if given, the cap in place of that
# of the record
function Get-DepVersion
{
    param([string]$Name, [hashtable]$Extra = @{}, [string]$Cap = "")

    $kind = Get-DepField $Name kind
    $src = Get-DepSource $Name
    $re = Get-DepField $Name tag
    $cap = if ($Cap) { $Cap } else { Get-DepField $Name cap }
    $fb = Get-DepField $Name fallback
    $v = ""
    $t = ""
    switch ($kind) {
        "release" {
            try {
                $r = Invoke-WebRequest -UseBasicParsing -Method Head `
                    -TimeoutSec 60 `
                    -Uri "https://github.com/$src/releases/latest"
                $uri = $r.BaseResponse.ResponseUri
                if (-not $uri) {
                    $uri = $r.BaseResponse.RequestMessage.RequestUri
                }
                $t = ("$uri" -split '/tag/')[-1]
            } catch {
            }
        }
        "tag" {
            try {
                $tags = git ls-remote --tags --refs --sort=-v:refname $src `
                            2> $null |
                        ForEach-Object { ($_ -split 'refs/tags/')[-1] }
            } catch {
                $tags = @()
            }
            foreach ($g in $tags) {
                if ("$g" -notmatch $re) { continue }
                $w = if ($Matches[1]) { $Matches[1] } else { "$g" }
                if ((-not $cap) -or $w.StartsWith("$cap.")) {
                    $v = $w
                    break
                }
            }
        }
        "probe" {
            $v = $fb
            $n = 0
            if ($fb.Substring(0, $fb.LastIndexOf('.')) -eq $cap) {
                $n = [int]$fb.Substring($fb.LastIndexOf('.') + 1)
            }
            while (Test-DepAnswers `
                       (Get-DepUrl $Name "$cap.$($n + 1)" $Extra)) {
                $n++
                $v = "$cap.$n"
            }
        }
        "text" {
            try {
                $t = (Invoke-WebRequest -UseBasicParsing -TimeoutSec 60 `
                          -Uri $src).Content.ToString().Trim()
                if ($t.Substring(0, $t.LastIndexOf('.')) -eq $cap) {
                    $v = $t
                }
            } catch {
            }
            $t = ""
        }
        "commit" { $v = $fb }
    }
    if ($t -and ("$t" -match $re)) {
        $v = if ($Matches[1]) { $Matches[1] } else { "$t" }
    }
    # a version whose file for Windows is not there is not taken
    if ($v -and ($v -ne $fb) -and ($kind -ne "probe")) {
        $u = Get-DepUrl $Name $v $Extra
        if ($u -and -not (Test-DepAnswers $u)) { $v = "" }
    }
    if ($v) { return $v }
    return $fb
}
# ----- END smspp deps helpers ---------------------------------------------- #

if (-not $Version) { $Version = Get-DepVersion fast-downward }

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
