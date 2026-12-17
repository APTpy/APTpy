#!/bin/bash
# Build a separate app without altering the supplied distribution.
set -euo pipefail
repo_dir="$(cd "$(dirname "$0")/.." && pwd)"
mkdir -p "$repo_dir/build"
build_dir="$(mktemp -d "$repo_dir/build/aptpy-v1.0.80.XXXXXX")"
app_dir="$build_dir/APTpy V1.0.80.app"
mkdir -p "$app_dir/Contents/MacOS" "$app_dir/Contents/Resources"
ditto "$repo_dir/source" "$app_dir/Contents/Resources"
cp "$repo_dir/packaging/macos/Info.plist" "$app_dir/Contents/Info.plist"
xcrun swiftc -parse-as-library -O \
  "$repo_dir/source/App.swift" "$repo_dir/source/Home.swift" \
  -framework Cocoa -framework WebKit \
  -o "$app_dir/Contents/MacOS/APTpy"
codesign --force --deep --sign - "$app_dir"
codesign --verify --deep --strict "$app_dir"
printf 'Built app: %s\n' "$app_dir"
