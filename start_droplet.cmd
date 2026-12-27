@echo off
setlocal
pushd "%~dp0"
if defined VIRTUAL_ENV (
    "%VIRTUAL_ENV%\Scripts\python.exe" -B droplet_app.py %*
) else if exist "%ProgramFiles%\ParaView 6.1.1\bin\pvpython.exe" (
    "%ProgramFiles%\ParaView 6.1.1\bin\pvpython.exe" --disable-registry droplet_app.py %*
) else (
    python -B droplet_app.py %*
)
if errorlevel 1 pause
popd
