@echo off
setlocal
cd /d "%~dp0"
set "PATH=C:\msys64\mingw64\bin;%PATH%"
gcc -std=c17 -Wall -Wextra -Wpedantic -O2 grid.c tests.c -o checks.exe -lm || exit /b 1
checks.exe || exit /b 1
gcc -std=c17 -Wall -Wextra -Wpedantic -O2 main.c grid.c -o GridLab.exe -static -lraylib -l:libglfw3.dll.a -lopengl32 -lgdi32 -lwinmm -lm -mwindows || exit /b 1
copy /Y "C:\msys64\mingw64\bin\glfw3.dll" "." >nul || exit /b 1
echo GridLab.exe is ready.
