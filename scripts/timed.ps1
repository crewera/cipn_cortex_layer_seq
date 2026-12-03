# Usage: .\timed.ps1 -Label "설명" -Command "python xxx.py"
# 명령의 시작/종료 시각과 소요 시간을 docs/command_timing_log.md 에 한 줄씩 누적 기록한다.
param(
    [Parameter(Mandatory = $true)][string]$Label,
    [Parameter(Mandatory = $true)][string]$Command
)
$root = Split-Path -Parent $PSScriptRoot
$log = Join-Path $root "docs\command_timing_log.md"
$start = Get-Date
Write-Host ("[START] {0}  {1}" -f $start.ToString("HH:mm:ss"), $Label)
Invoke-Expression $Command
$code = $LASTEXITCODE
$end = Get-Date
$el = $end - $start
$elStr = "{0:N1}s" -f $el.TotalSeconds
$status = if ($code -eq 0 -or $null -eq $code) { "OK" } else { "exit $code" }
$cmdEsc = $Command.Replace('|', '\|')
$line = "| {0} | {1} | {2} | {3} | {4} | ``{5}`` |" -f $start.ToString("HH:mm:ss"), $end.ToString("HH:mm:ss"), $elStr, $status, $Label, $cmdEsc
Add-Content -Path $log -Value $line -Encoding UTF8
Write-Host ("[END]   {0}  elapsed {1}  ({2})" -f $end.ToString("HH:mm:ss"), $elStr, $status)
