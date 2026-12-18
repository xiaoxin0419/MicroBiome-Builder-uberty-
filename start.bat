@echo off
chcp 65001 >nul
cd /d "%~dp0"

rem 打包后的文件夹自带 python.exe；在源码目录运行时退回系统 python
if exist "%~dp0python.exe" (
    "%~dp0python.exe" main.py
) else (
    python main.py
)

rem 窗口关闭后暂停，方便查看可能的报错信息
pause
