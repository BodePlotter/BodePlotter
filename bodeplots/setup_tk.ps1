# ============================================================================
# setup_tk.ps1 - Vendor Python 3.13 Tcl/Tk into _tk/ for TkAgg fallback
# Run from the bodeplots source tree root (after untarring the .tgz)
# Requires: Python 3.13 installed with Tcl/Tk support
#
# Bode-Plots 0.0.7
#
# (c) 2025, 2026 by Bode Plotter
#
# MIT License
#
# Copyright (c) 2025, 2026 Bode Plotter
# Bode plot implementation for the handheld oscilloscope OWON HDS320S
# Modifications were done by Bode Plotter with assistance from AI sourced
# using VS Code with Cline; the backend was ollama
# fabricaai/swift-qwen4-gsq:iq3_xxs-bf16 (made to look like gpt-4o:latest for
# Cline) with additional inputs from Google AI.
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.
# ============================================================================

Write-Host "=== Bode-Plots Windows Tcl/Tk & License Setup ===" -ForegroundColor Cyan

# Locate base Python 3.13 installation (venvs don't contain DLLs/tcl)
$basePy = python -c "import sys; print(sys.base_prefix)"
Write-Host "Base Python found at: $basePy"

# Verify Tcl/Tk files exist in base Python
$tclDll = "$basePy\DLLs\tcl86t.dll"
$tkDll = "$basePy\DLLs\tk86t.dll"
$tclPyd = "$basePy\DLLs\_tkinter.pyd"
$pyLicense = "$basePy\LICENSE.txt"

if (-not (Test-Path -LiteralPath $tclDll)) {
    Write-Host "ERROR: tcl86t.dll not found in $basePy\DLLs\" -ForegroundColor Red
    Write-Host "Re-run Python installer -> Modify -> check 'tcl/tk and IDLE'" -ForegroundColor Yellow
    exit 1
}

if (-not (Test-Path -LiteralPath $pyLicense)) {
    Write-Host "ERROR: LICENSE.txt not found in $basePy\" -ForegroundColor Red
    exit 1
}

if (-not (Test-Path -LiteralPath ".\LICENSE")) {
    Write-Host "ERROR: Root .\LICENSE file not found (must run from repo root)" -ForegroundColor Red
    exit 1
}

# Target: src/bodeplots/_tk (inside the package, not root)
$tkTarget = ".\src\bodeplots\_tk"
Write-Host "Target _tk dir: $tkTarget"

# Create _tk directory if it does not exist
if (-not (Test-Path -LiteralPath $tkTarget)) {
    New-Item -ItemType Directory -Path $tkTarget -Force | Out-Null
    Write-Host "Created _tk directory: $tkTarget" -ForegroundColor Green
}

# Clean existing _tk (keep tkinter/ subpackage if present)
Remove-Item -Recurse -Force -LiteralPath "$tkTarget\tcl8.6" -ErrorAction SilentlyContinue
Remove-Item -Recurse -Force -LiteralPath "$tkTarget\tk8.6" -ErrorAction SilentlyContinue
Remove-Item -Force -LiteralPath "$tkTarget\tcl86t.dll" -ErrorAction SilentlyContinue
Remove-Item -Force -LiteralPath "$tkTarget\tk86t.dll" -ErrorAction SilentlyContinue
Remove-Item -Force -LiteralPath "$tkTarget\_tkinter.pyd" -ErrorAction SilentlyContinue
Remove-Item -Force -LiteralPath "$tkTarget\LICENSE.txt" -ErrorAction SilentlyContinue

# 1. Copy _tkinter extension and Tcl/Tk DLLs
Write-Host "Copying DLLs and _tkinter.pyd..." -ForegroundColor Green
Copy-Item -LiteralPath "$basePy\DLLs\_tkinter.pyd" -Destination "$tkTarget\_tkinter.pyd" -Force
Copy-Item -LiteralPath "$basePy\DLLs\tcl86t.dll" -Destination "$tkTarget\tcl86t.dll" -Force
Copy-Item -LiteralPath "$basePy\DLLs\tk86t.dll" -Destination "$tkTarget\tk86t.dll" -Force

# Copy zlib/ffi if present (some Python builds need these)
$dllPath = "$basePy\DLLs"
Get-ChildItem -LiteralPath $dllPath -Filter "*.dll" | Where-Object { $_.Name -match "libffi|zlib" } | ForEach-Object {
    Write-Host "Copying $($_.Name)..." -ForegroundColor Green
    Copy-Item -LiteralPath $_.FullName -Destination "$tkTarget\$($_.Name)" -Force
}

# 2. Copy pure-Python tkinter package (if not already present)
if (-not (Test-Path -LiteralPath "$tkTarget\tkinter\__init__.py")) {
    Write-Host "Copying tkinter package..." -ForegroundColor Green
    Copy-Item -Recurse -LiteralPath "$basePy\Lib\tkinter" -Destination "$tkTarget\tkinter" -Force
}

# 3. Copy Tcl/Tk data directories
Write-Host "Copying Tcl/Tk data files..." -ForegroundColor Green
Copy-Item -Recurse -LiteralPath "$basePy\tcl\tcl8.6" -Destination "$tkTarget\tcl8.6" -Force
Copy-Item -Recurse -LiteralPath "$basePy\tcl\tk8.6" -Destination "$tkTarget\tk8.6" -Force

# 4. Copy Python 3.13 & Tcl/Tk License into _tk/ (accompany the vendored DLLs)
Write-Host "Copying Python 3.13 and Tcl/Tk license into _tk/..." -ForegroundColor Green
Copy-Item -LiteralPath $pyLicense -Destination "$tkTarget\LICENSE.txt" -Force

# 5. Append the third-party notice to the root LICENSE so the Windows installer
#    displays it. The root LICENSE is bundled by briefcase (license-files) and
#    is what the installer license screen shows. Idempotent: the notice is only
#    appended when not already present, so repeated runs don't duplicate it.
#    Linux builds never run this script, so their LICENSE stays pure MIT.
Write-Host "Updating root LICENSE with third-party notice..." -ForegroundColor Green
$licenseText = Get-Content -LiteralPath ".\LICENSE" -Raw
if ($licenseText -notmatch "THIRD-PARTY SOFTWARE NOTICES") {
    $thirdPartyNotice = @"
THIRD-PARTY SOFTWARE NOTICES

This Windows distribution bundles Python 3.13 (Python Software Foundation
License Version 2) and Tcl/Tk 8.6 (Tcl/Tk BSD-style License). Full license
texts are included alongside the vendored binaries under _tk\LICENSE.txt.
"@
    Set-Content -LiteralPath ".\LICENSE" -Value ($licenseText.TrimEnd() + $thirdPartyNotice) -Encoding ASCII -NoNewline
    Write-Host "   Appended third-party notice to LICENSE" -ForegroundColor Green
} else {
    Write-Host "   LICENSE already contains the third-party notice; skipping" -ForegroundColor Yellow
}

# 6. Regenerate LICENSE.rtf from the clean MIT LICENSE + third-party notice.
#    NOTE: Briefcase 0.3.20's WiX template uses a custom dialog flow with no
#    license screen, so this file is not displayed by the installer; it is kept
#    for completeness and is regenerated (not appended) each run.
Write-Host "Regenerating LICENSE.rtf..." -ForegroundColor Green
$baseLicenseText = Get-Content -LiteralPath ".\LICENSE" -Raw
$rtfBody = ($baseLicenseText.TrimEnd() -replace "`r?`n", "\par`r`n")
$thirdPartyRtf = @"
\par
\par
THIRD-PARTY SOFTWARE NOTICES\par
\par
This Windows distribution bundles Python 3.13 (Python Software Foundation\par
License Version 2) and Tcl/Tk 8.6 (Tcl/Tk BSD-style License). Full license\par
texts are included alongside the vendored binaries under _tk\LICENSE.txt.\par
"@
$fullRtf = "{\rtf1\ansi\deff0{\fonttbl{\f0 Consolas;}}\fs20 " + $rtfBody + $thirdPartyRtf + "`r`n}"
Set-Content -LiteralPath ".\LICENSE.rtf" -Value $fullRtf -Encoding ASCII -NoNewline

Write-Host "`n=== Verification ===" -ForegroundColor Cyan
$checks = @(
    "$tkTarget\_tkinter.pyd",
    "$tkTarget\tcl86t.dll",
    "$tkTarget\tk86t.dll",
    "$tkTarget\tkinter\__init__.py",
    "$tkTarget\tcl8.6\init.tcl",
    "$tkTarget\tk8.6\tk.tcl",
    "$tkTarget\LICENSE.txt",
    ".\LICENSE.rtf"
)
$allOk = $true
foreach ($f in $checks) {
    if (Test-Path -LiteralPath $f) {
        Write-Host "  OK: $f" -ForegroundColor Green
    } else {
        Write-Host "  MISSING: $f" -ForegroundColor Red
        $allOk = $false
    }
}

if ($allOk) {
    Write-Host "`n=== SUCCESS: TkAgg fallback and Windows licences ready ===" -ForegroundColor Green
    Write-Host "Run: briefcase create windows app"
    Write-Host "Then: briefcase build -v"
    Write-Host "Then: briefcase package windows --adhoc-sign"
} else {
    Write-Host "`n=== ERROR: Missing files ===" -ForegroundColor Red
    Write-Host "Check Python installation has Tcl/Tk support"
    exit 1
}
