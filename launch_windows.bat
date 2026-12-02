@echo off
REM Double-click launcher for Windows (runs 100% locally on 127.0.0.1)
cd /d "%~dp0"

if exist ".venv\Scripts\activate.bat" (
  call ".venv\Scripts\activate.bat"
)

echo Starting Plant MS/MS Metabolomics Local App...
python app.py
pause
