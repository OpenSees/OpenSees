<#
Deployment check for the packaged OpenSees / OpenSeesSP / OpenSeesMP binaries.

Runs on a machine WITHOUT oneAPI, Visual Studio or Python (Windows Sandbox, or a clean PC),
using only Windows PowerShell 5.1. It runs models.tcl exactly as verify.py does: serial,
then OpenSeesSP and OpenSeesMP at 1, 2 and 4 ranks. It writes the raw outputs, per-run logs
and runs.tsv into -Out. The numbers are checked afterwards on the build machine:

    cmd /c .\makeWinMPI.bat --stages deploycheck

Nothing is added to PATH and no Intel MPI or Tcl variable is set. The binaries must find
impi.dll, libfabric, the hydra proxies and the Tcl library from the package layout alone.

Usage:
    powershell -ExecutionPolicy Bypass -File deploy_check.ps1 -Kit <kit dir> -Out <results dir>
#>
param(
    [Parameter(Mandatory = $true)][string]$Kit,
    [Parameter(Mandatory = $true)][string]$Out,
    [string]$Ranks = "1,2,4",
    [int]$TimeoutSec = 900
)
$ErrorActionPreference = "Stop"
New-Item -ItemType Directory -Force $Out | Out-Null
# Absolute paths: every run starts in $Out, so a relative -Kit or -Out would not be found.
$Kit = (Resolve-Path -LiteralPath $Kit).Path
$Out = (Resolve-Path -LiteralPath $Out).Path
$bin = Join-Path $Kit "package\bin"
$script = Join-Path $Kit "models.tcl"
Get-ChildItem $Out -File | Remove-Item -Force

# --- record the environment: this check means something only on a machine without oneAPI ---
$envLines = @()
$envLines += "computer`t$env:COMPUTERNAME"
$envLines += "user`t$env:USERNAME"
$envLines += "os`t$((Get-CimInstance Win32_OperatingSystem).Caption) $([Environment]::OSVersion.Version)"
$envLines += "cpu`t$((Get-CimInstance Win32_Processor | Select-Object -First 1).Name)"
$envLines += "logical_cpus`t$([Environment]::ProcessorCount)"
$oneapiDir = Join-Path ${env:ProgramFiles(x86)} "Intel\oneAPI"
$envLines += "oneapi_dir_present`t$(Test-Path $oneapiDir)"
foreach ($v in "ONEAPI_ROOT", "I_MPI_ROOT", "MKLROOT", "CMPLR_ROOT", "TCL_LIBRARY", "VCToolsInstallDir") {
    $val = [Environment]::GetEnvironmentVariable($v)
    $envLines += "env_$v`t$(if ($val) { $val } else { '<unset>' })"
}
foreach ($exe in "ifx.exe", "icx.exe", "cl.exe", "impi.dll", "mpiexec.exe", "python.exe") {
    $hit = (Get-Command $exe -ErrorAction SilentlyContinue | Select-Object -First 1).Source
    $envLines += "on_path_$exe`t$(if ($hit) { $hit } else { '<none>' })"
}
$sys32 = Join-Path $env:windir "System32"
foreach ($dll in "vcruntime140.dll", "msvcp140.dll", "libifcoremd.dll", "libmmd.dll", "impi.dll") {
    $envLines += "system32_$dll`t$(Test-Path (Join-Path $sys32 $dll))"
}
$envLines | Set-Content -Encoding UTF8 (Join-Path $Out "environment.txt")
$envLines | ForEach-Object { Write-Host $_ }

# --- runs ---
$runs = @(@{ name = "serial-1"; mode = "serial"; file = (Join-Path $bin "OpenSees.exe"); args = @("`"$script`"") })
foreach ($pair in @(@("sp", "OpenSeesSP.exe"), @("mp", "OpenSeesMP.exe"))) {
    foreach ($n in $Ranks.Split(",")) {
        $runs += @{ name = "$($pair[0])-$n"; mode = $pair[0]; file = (Join-Path $bin "mpiexec.exe");
                    args = @("-n", $n, "`"$(Join-Path $bin $pair[1])`"", "`"$script`"") }
    }
}

$tsv = @("name`texit`tseconds")
foreach ($r in $runs) {
    $prefix = Join-Path $Out $r.name
    $env:OPS_MODE = $r.mode
    $env:OPS_OUT = $prefix
    Write-Host "=== $($r.name)"
    $sw = [Diagnostics.Stopwatch]::StartNew()
    $p = Start-Process -FilePath $r.file -ArgumentList $r.args -WorkingDirectory $Out -NoNewWindow -PassThru `
        -RedirectStandardOutput "$prefix.stdout.txt" -RedirectStandardError "$prefix.stderr.txt"
    $null = $p.Handle   # keep the handle so ExitCode is available after exit
    if (-not $p.WaitForExit($TimeoutSec * 1000)) {
        # /T: mpiexec's children too (the hydra proxies and the OpenSees ranks)
        Start-Process -FilePath (Join-Path $env:windir "System32\taskkill.exe") `
            -ArgumentList "/PID", $p.Id, "/T", "/F" -NoNewWindow -Wait
        if (-not $p.HasExited) { $p.Kill() }
        $code = "timeout"
    } else {
        $code = $p.ExitCode
    }
    $sw.Stop()
    $secs = "{0:F2}" -f $sw.Elapsed.TotalSeconds
    $log = @("CMD $($r.file) $($r.args -join ' ')", "EXIT $code", "--- stdout") +
           (Get-Content "$prefix.stdout.txt" -ErrorAction SilentlyContinue) + @("--- stderr") +
           (Get-Content "$prefix.stderr.txt" -ErrorAction SilentlyContinue)
    $log | Set-Content -Encoding UTF8 "$prefix.log"
    Remove-Item "$prefix.stdout.txt", "$prefix.stderr.txt" -ErrorAction SilentlyContinue
    $tsv += "$($r.name)`t$code`t$secs"
    Write-Host "    exit $code, $secs s"
}
$tsv | Set-Content -Encoding UTF8 (Join-Path $Out "runs.tsv")
"finished $(Get-Date -Format s)" | Set-Content -Encoding UTF8 (Join-Path $Out "done.txt")
Write-Host "Deployment runs finished. Results in $Out"
