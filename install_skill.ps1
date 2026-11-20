# Install (or update) this kit as a Claude Code skill: ~/.claude/skills/chemdraw-figures
$ErrorActionPreference = 'Stop'
$src = Split-Path -Parent $MyInvocation.MyCommand.Path
$dst = Join-Path $HOME '.claude\skills\chemdraw-figures'
New-Item -ItemType Directory -Force -Path $dst | Out-Null
foreach ($item in @('SKILL.md', 'README.md', 'LICENSE', 'requirements.txt', 'pyproject.toml', 'cdxkit', 'styles', 'examples', 'tests', 'install_skill.ps1', 'install_skill.sh')) {
  $p = Join-Path $src $item
  if (Test-Path $p) { Copy-Item -Recurse -Force -Path $p -Destination $dst }
}
Get-ChildItem -Recurse -Directory -Path $dst -Filter '__pycache__' | Remove-Item -Recurse -Force
Write-Output "installed to $dst"
