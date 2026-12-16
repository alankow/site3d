@echo off
setlocal
cd /d "%~dp0"
rem --- Site 3D : premier lancement = installation (quelques minutes), ensuite demarrage direct
rem     Necessite Python 3.11, 3.12 ou 3.13 (certaines bibliotheques n'existent pas encore pour 3.14+)

if exist .venv\installed.ok goto run

if exist .venv rmdir /s /q .venv

set PYV=
for %%v in (3.12 3.13 3.11) do (
  if not defined PYV ( py -%%v -c "import sys" >nul 2>&1 && set "PYV=%%v" )
)
if not defined PYV (
  echo Python 3.12 n'est pas installe : installation...
  py install 3.12 >nul 2>&1 || winget install -e --id Python.Python.3.12 --silent --accept-package-agreements --accept-source-agreements
  py -3.12 -c "import sys" >nul 2>&1 && set "PYV=3.12"
)
if not defined PYV (
  echo.
  echo Impossible de trouver ou d'installer Python 3.12.
  echo Installe-le a la main :  winget install Python.Python.3.12   puis relance start.bat
  pause
  exit /b 1
)

echo Creation de l'environnement avec Python %PYV%...
py -%PYV% -m venv .venv || (echo Echec de creation du venv & pause & exit /b 1)
.venv\Scripts\python.exe -m pip install --upgrade pip
.venv\Scripts\python.exe -m pip install --only-binary=:all: -r requirements.txt || (echo. & echo Echec de l'installation des bibliotheques. & pause & exit /b 1)
echo ok> .venv\installed.ok

:run
start "" http://localhost:8765
.venv\Scripts\python.exe server.py
pause
