@echo off
rem Build npphenfast.dll with MSVC (x64) and copy it into the R and Python packages.
setlocal
set "VSWHERE=%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe"
for /f "usebackq tokens=*" %%i in (`"%VSWHERE%" -latest -products * -property installationPath`) do set "VSDIR=%%i"
set "PATH=%ProgramFiles(x86)%\Microsoft Visual Studio\Installer;%PATH%"
call "%VSDIR%\VC\Auxiliary\Build\vcvars64.bat" >nul || exit /b 1
cd /d "%~dp0"
if not exist build mkdir build
cl /nologo /O2 /Oi /arch:AVX2 /fp:precise /EHsc /std:c++17 /MT /W3 /D_CRT_SECURE_NO_WARNINGS /LD ^
   src\npphen_core.cpp src\capi.cpp /Fobuild\ /Febuild\npphenfast.dll /link /NOLOGO || exit /b 1
copy /y build\npphenfast.dll R\npphenfast\inst\libs\x64\npphenfast.dll >nul
copy /y build\npphenfast.dll python\npphen_fast\npphenfast.dll >nul
echo built build\npphenfast.dll
