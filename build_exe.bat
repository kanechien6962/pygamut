@echo off
pip show pyinstaller >nul 2>&1 || pip install pyinstaller

pyinstaller --onefile --windowed ^
  --icon "Ilitek_256x256.ico" ^
  --add-data "Ilitek_256x256.ico;." ^
  --collect-all matplotlib ^
  --collect-all PyQt6 ^
  --name "IliGamutAnalyzer" ^
  gamut_analyzer.py
echo Done! Check dist\IliGamutAnalyzer.exe
pause