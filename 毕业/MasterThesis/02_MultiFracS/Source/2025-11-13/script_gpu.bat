@echo off
chcp 936 >nul
rem 定义要拷贝文件的源文件夹路径，这里需要你根据实际情况修改
set "source_folder=Z:\git_AFDEM2D-3D\AFDEM2D-3D\x64\Release_GPU"

rem 检查源文件夹是否存在
if not exist "%source_folder%" (
    echo 源文件夹 %source_folder% 不存在。
    pause
    exit /b
)

rem 拷贝 .dll 文件到当前目录
for %%i in ("%source_folder%\*.dll") do (
    copy "%%i" .
)

echo .dll 文件拷贝完成。



@echo off
rem 定义要拷贝文件的源文件夹路径，你需要根据实际情况修改
set "source_folder=Z:\git_AFDEM2D-3D\AFDEM2D-3D\x64\Release_GPU\protected"

rem 检查源文件夹是否存在
if not exist "%source_folder%" (
    echo 源文件夹 %source_folder% 不存在。
    pause
    exit /b
)

rem 检查MultiFracS.exe文件是否存在于源文件夹中
if not exist "%source_folder%\MultiFracS_GPU.exe" (
    echo 在 %source_folder% 中未找到 MultiFracS_GPU.exe 文件。
    pause
    exit /b
)

rem 拷贝MultiFracS.exe文件到当前目录
copy "%source_folder%\MultiFracS_GPU.exe" .

echo MultiFracS_GPU.exe 文件拷贝完成。



@echo off
rem 检查当前目录下是否存在MultiFracS_GPU.exe文件
if exist "MultiFracS_GPU.exe" (
    rem 如果存在，则进行重命名操作
    ren "MultiFracS_GPU.exe" "MultiFracS.exe"
    echo 文件重命名成功，已将 MultiFracS_GPU.exe 重命名为 MultiFracS.exe。
) else (
    rem 如果不存在，输出提示信息
    echo 当前目录下未找到 MultiFracS_GPU.exe 文件。
)

pause