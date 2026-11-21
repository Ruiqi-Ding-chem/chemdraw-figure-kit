"""cdxkit.chemdraw - optional: let a locally installed ChemDraw (Windows, COM automation) open a
CDXML file and save it again as .png / .cdx / .emf / .cdxml.

This is how you confirm that a generated file really opens in ChemDraw, and it gives a PNG
rendered by ChemDraw itself (about 300 dpi at 100 % size).

    python -m cdxkit.chemdraw figure.cdxml figure_cd.png figure.cdx

Safety: if ChemDraw is already running (the user may have unsaved work open), nothing is done
unless allow_running=True; even then this module never quits a ChemDraw it did not start.
"""
from __future__ import annotations

import os
import subprocess
import sys

_PS = r'''
$ErrorActionPreference = 'Stop'
$src = $args[0]
$outs = $args[1..($args.Count - 1)]
$before = @(Get-Process ChemDraw* -ErrorAction SilentlyContinue | Where-Object { $_.Threads.Count -gt 0 } | ForEach-Object { $_.Id })
$app = $null
foreach ($prog in @('ChemDraw_x64.Application', 'ChemDraw.Application')) {
  try { $app = New-Object -ComObject $prog; break } catch {}
}
if ($app -eq $null) { Write-Output 'ERROR no ChemDraw COM server'; exit 2 }
try {
  $doc = $app.Documents.Open($src)
  foreach ($o in $outs) { $doc.SaveAs($o); Write-Output ('saved ' + $o) }
  $doc.Close()
} finally {
  if ($before.Count -eq 0) { $app.Quit() }
  [System.Runtime.InteropServices.Marshal]::ReleaseComObject($app) | Out-Null
}
'''


def chemdraw_running():
    """True if a live ChemDraw process exists. A process that has already exited but is still
    listed (no threads left, e.g. after a killed automation script) does not count."""
    if os.name != 'nt':
        return False
    r = subprocess.run(['powershell', '-NoProfile', '-Command',
                        "@(Get-Process ChemDraw* -ErrorAction SilentlyContinue | "
                        "Where-Object { $_.Threads.Count -gt 0 }).Count"],
                       capture_output=True, text=True)
    try:
        return int(r.stdout.strip() or 0) > 0
    except ValueError:
        return False


def export(cdxml, outputs, allow_running=False, timeout=180):
    """open `cdxml` in ChemDraw and save it as each path in `outputs` (format by extension:
    .png .cdx .emf .cdxml; ChemDraw silently skips .pdf). Returns the list of written paths."""
    if os.name != 'nt':
        raise RuntimeError('ChemDraw automation is only available on Windows')
    if chemdraw_running() and not allow_running:
        raise RuntimeError('ChemDraw is already running; close it first (or pass allow_running=True)')
    src = os.path.abspath(cdxml)
    outs = [os.path.abspath(o) for o in outputs]
    for o in outs:
        os.makedirs(os.path.dirname(o), exist_ok=True)
    import tempfile
    fd, ps1 = tempfile.mkstemp(suffix='.ps1')
    with os.fdopen(fd, 'w', encoding='utf-8-sig') as f:
        f.write(_PS)
    try:
        r = subprocess.run(['powershell', '-NoProfile', '-ExecutionPolicy', 'Bypass', '-File', ps1, src] + outs,
                           capture_output=True, text=True, timeout=timeout)
    finally:
        os.remove(ps1)
    if r.returncode != 0 or 'ERROR' in r.stdout:
        raise RuntimeError('ChemDraw export failed:\n' + r.stdout + r.stderr)
    return [o for o in outs if os.path.exists(o)]


if __name__ == '__main__':
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    for p in export(sys.argv[1], sys.argv[2:]):
        print('wrote', p)
