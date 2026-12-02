@echo off
rem Opens the aircraft in OpenSCAD and keeps it in sync with the Design-Build-Fly repo.
rem In OpenSCAD tick: Design > Automatic Reload and Preview (once).
cd /d "%~dp0"
python repo_bridge.py --once
start "" "C:\Program Files\OpenSCAD\openscad.exe" "%~dp0live.scad"
python repo_bridge.py
