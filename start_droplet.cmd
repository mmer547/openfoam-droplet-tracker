@echo off
setlocal
pushd "%~dp0" || exit /b 1
set "venv=.venv"
if defined VIRTUAL_ENV if exist "%VIRTUAL_ENV%\Scripts\python.exe" set "venv=%VIRTUAL_ENV%"
for %%P in (pvpython.exe) do set "pv=%%~$PATH:P"
if not defined pv (
    for /d %%D in ("%ProgramFiles%\ParaView *") do if exist "%%~fD\bin\pvpython.exe" set "pv=%%~fD\bin\pvpython.exe"
)
if exist "%venv%\Scripts\python.exe" (
    "%venv%\Scripts\python.exe" -B droplet_app.py %*
) else if defined pv (
    "%pv%" --disable-registry droplet_app.py %*
) else (
    python -B droplet_app.py %*
)
set "result=%errorlevel%"
if not "%result%"=="0" pause
popd
exit /b %result%
