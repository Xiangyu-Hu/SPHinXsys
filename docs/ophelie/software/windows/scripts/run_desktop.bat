@echo off
setlocal
call "C:\Program Files (x86)\Intel\oneAPI\setvars.bat" intel64
set SPHINXSYS_SYCL_DEVICE=cpu
set OPHELIE_BUILD_ROOT=D:\sxbuild
set PYTHONPATH=D:\SPHinXsys-Github\SPHinXsys-source\software
cd /d D:\SPHinXsys-Github\SPHinXsys-source\software
python -m ophelie_desktop
endlocal
