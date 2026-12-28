@echo off
setlocal
pushd "%~dp0" || exit /b 1
set "caseName=tee-v2606"
if exist "droplet-results\%caseName%" set "caseName=tee-v2606-%RANDOM%"
echo Checking OpenFOAM-Keysight-v2606...
wsl.exe -d OpenFOAM-Keysight-v2606 --cd "%CD%" --exec bash -c "set -o pipefail; tr -d '\r' < validation/tee/Allrun | bash -s -- %caseName%"
if errorlevel 1 goto failed
if not exist "droplet-results\%caseName%\tee.foam" goto failed
echo Checking the flow and tracking 859 droplets ...
"%ProgramFiles%\ParaView 6.1.1\bin\pvpython.exe" --disable-registry tools\check_tee_injection.py "droplet-results\%caseName%"
set "result=%errorlevel%"
goto finish
:failed
set "result=1"
:finish
if not "%result%"=="0" echo Run stopped. Check the message above and the case logs.
popd
pause
exit /b %result%
