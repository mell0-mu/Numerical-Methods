# Численные методы. Вариант 12

Язык: C++17.

В заданиях №5, 6, 8 и 10 для построения графиков используется Matplot++.

Команды выполняются в папке с нужным `.cpp` файлом. Имя файла в примерах необходимо заменить на соответствующее заданию.

## macOS

Установите компилятор командой `xcode-select --install`. Для графиков установите библиотеки через [Homebrew](https://brew.sh/).

```sh
brew install matplotplusplus gnuplot
gnuplot -e 'set terminal qt'
```

**Без Matplot++**

```sh
clang++ -std=c++17 hw7_Lagrange_and_Newton_Interpolation.cpp -o hw7 && ./hw7
```

**С Matplot++**

```sh
prefix=$(brew --prefix)
clang++ -std=c++17 hw5_Simple_Iteration_and_Newton.cpp -I"$prefix/include" -L"$prefix/lib" -Wl,-rpath,"$prefix/lib" -lmatplot -o hw5 && ./hw5
```

## Windows x64

**Сборка на Windows не проверялась.**

Установите [Visual Studio Build Tools](https://visualstudio.microsoft.com/visual-cpp-build-tools/) с поддержкой C++. Выполняйте команды в **x64 Native Tools Command Prompt for VS**.

**Без Matplot++**

```bat
cl /std:c++17 /EHsc /utf-8 /Fe:hw7.exe hw7_Lagrange_and_Newton_Interpolation.cpp && hw7.exe
```

**С Matplot++**

Установите [gnuplot](https://www.gnuplot.info/download.html) с поддержкой Qt и добавьте его папку `bin` в `PATH`. Укажите путь к [vcpkg](https://learn.microsoft.com/ru-ru/vcpkg/get_started/get-started) в первой строке.

```bat
set "VCPKG_ROOT=C:\vcpkg"
gnuplot -e "set terminal qt"
"%VCPKG_ROOT%\vcpkg.exe" install matplotplusplus:x64-windows
set "LIBS=%VCPKG_ROOT%\installed\x64-windows"
set "PATH=%LIBS%\bin;%PATH%"
cl /std:c++17 /EHsc /utf-8 /MD /Fe:hw5.exe /I"%LIBS%\include" hw5_Simple_Iteration_and_Newton.cpp /link /LIBPATH:"%LIBS%\lib" matplot.lib && hw5.exe
```
