@echo off
set "PATH=%ProgramFiles(x86)%\Microsoft Visual Studio\Installer;%PATH%"
for /f "usebackq tokens=*" %%i in (`vswhere -latest -products * -property installationPath`) do set "VSDIR=%%i"
call "%VSDIR%\VC\Auxiliary\Build\vcvars64.bat" >nul
cd /d "%~dp0"
cl /nologo /O2 /Oi /arch:AVX2 /fp:precise /EHsc /std:c++17 /MT /D_CRT_SECURE_NO_WARNINGS %1.cpp /Fe:%1.exe && .\%1.exe
