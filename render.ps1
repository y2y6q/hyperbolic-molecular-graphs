# Render every slide of the deck to PNG with PowerPoint itself, for visual QA.
#
#   powershell -ExecutionPolicy Bypass -File .\render.ps1 [deck.pptx]

param([string]$deck = "MATH8720_Final_Talk_v3.pptx", [string]$outDir = "final_png")

$ErrorActionPreference = "Stop"
$here = $PSScriptRoot
$path = Join-Path $here $deck
$out  = Join-Path $here $outDir
if (-not (Test-Path $out)) { New-Item -ItemType Directory -Path $out | Out-Null }
Get-ChildItem -Path $out -Filter *.png | Remove-Item -Force

$app  = New-Object -ComObject PowerPoint.Application
$pres = $null
try {
    # ReadOnly, Untitled, WithWindow
    $pres = $app.Presentations.Open($path, $true, $false, $false)
    $i = 0
    foreach ($sl in $pres.Slides) {
        $i++
        $sl.Export((Join-Path $out ("slide{0:D2}.png" -f $i)), "PNG", 1400, 788)
    }
    Write-Output "exported $i slides to $out"
}
finally {
    if ($pres) { try { $pres.Close() } catch { } }
    try { $app.Quit() } catch { }
    [System.Runtime.InteropServices.Marshal]::ReleaseComObject($app) | Out-Null
}
