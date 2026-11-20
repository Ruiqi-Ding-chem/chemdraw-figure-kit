#!/usr/bin/env sh
# Install (or update) this kit as a Claude Code skill: ~/.claude/skills/chemdraw-figures
set -e
src="$(cd "$(dirname "$0")" && pwd)"
dst="$HOME/.claude/skills/chemdraw-figures"
mkdir -p "$dst"
for item in SKILL.md README.md LICENSE requirements.txt pyproject.toml cdxkit styles examples tests install_skill.ps1 install_skill.sh; do
  [ -e "$src/$item" ] && cp -R "$src/$item" "$dst/"
done
find "$dst" -name __pycache__ -type d -prune -exec rm -rf {} +
echo "installed to $dst"
