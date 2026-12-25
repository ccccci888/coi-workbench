param([int]$Port = 8787)

$ErrorActionPreference = 'Stop'
$projectDirectory = Split-Path -Parent $PSScriptRoot
$pythonExecutable = Join-Path $projectDirectory '.venv\Scripts\python.exe'
$localUrl = "http://127.0.0.1:$Port"

function Test-Workbench {
    try {
        $response = Invoke-WebRequest -Uri "$localUrl/api/health" -UseBasicParsing -TimeoutSec 2
        $health = $response.Content | ConvertFrom-Json
        return ($health.status -eq 'ok' -and $health.reference_version -in @('coi-r66-v1','coi-expanded-v1'))
    } catch {
        return $false
    }
}

if ($Port -lt 1024 -or $Port -gt 65535) {
    throw 'Port must be between 1024 and 65535.'
}
if (Test-Workbench) {
    Write-Host "Workbench is already running: $localUrl"
    exit 0
}
if (-not (Test-Path -LiteralPath $pythonExecutable -PathType Leaf)) {
    throw 'Python environment missing. See docs/workbench.md for installation.'
}

$logDirectory = Join-Path $projectDirectory 'var\workbench\logs'
New-Item -ItemType Directory -Path $logDirectory -Force | Out-Null
$logStamp = Get-Date -Format 'yyyyMMdd-HHmmss-fff'
$stdoutLog = Join-Path $logDirectory "server-$logStamp.stdout.log"
$stderrLog = Join-Path $logDirectory "server-$logStamp.stderr.log"

# A separate hidden process keeps serving when this launcher exits.
$serverProcess = Start-Process -FilePath $pythonExecutable `
    -ArgumentList @('-m', 'fishbarcode.workbench', '--port', $Port.ToString()) `
    -WorkingDirectory $projectDirectory -WindowStyle Hidden -PassThru `
    -RedirectStandardOutput $stdoutLog -RedirectStandardError $stderrLog

for ($attempt = 0; $attempt -lt 30; $attempt++) {
    if (Test-Workbench) {
        $homepageResponse = Invoke-WebRequest -Uri "$localUrl/" -UseBasicParsing -TimeoutSec 5
        if ($homepageResponse.StatusCode -ne 200 -or $homepageResponse.Content -notmatch 'COI Workbench') {
            throw "Unexpected home page. See $stderrLog"
        }
        Write-Host "Workbench started (PID $($serverProcess.Id)): $localUrl"
        Write-Host 'Refresh your browser. No login startup or scheduled task has been installed.'
        exit 0
    }
    $serverProcess.Refresh()
    if ($serverProcess.HasExited) {
        throw "Server exited before becoming ready. See $stderrLog"
    }
    Start-Sleep -Milliseconds 300
}
throw "Startup timed out. See $stderrLog"
