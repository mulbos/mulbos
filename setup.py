import os

def replace_text(file_in,file_out,old_text,new_text):
    os.system("sed" + " 's|"+old_text+"|"+new_text+"|g'" + " " + file_in + " > " + file_out)

# choose ifx or gfortran:
Compiler_Fortran = "ifx"

home=os.getcwd()

if Compiler_Fortran == "gfortran":
    Compiler_new = "FC = gfortran"
else:
    Compiler_new = "FC = ifx"

# default compiler (do not change this):
Compiler_old = "FC = ifx"

# install tools/
os.chdir("tools/FormCalc_Tools")
os.system("make clean")
print("install FormCalc_Tools ...")
replace_text("./makefile","./makefile.tmp",Compiler_old,Compiler_new)
os.system("make -f makefile.tmp clean")
os.system("make -f makefile.tmp")
os.system("rm -f makefile.tmp")
os.chdir("../integrators/basesv5.1")
os.system("make clean")
print("install basesv5.1 ...")
replace_text("./makefile","./makefile.tmp",Compiler_old,Compiler_new)
os.system("make -f makefile.tmp clean")
os.system("make -f makefile.tmp")
os.system("rm -f makefile.tmp")
os.system("rm -f *.o")
os.chdir("../../loops/LoopInts")
os.system("make clean")
print("install LoopInts ...")
replace_text("./makefile","./makefile.tmp",Compiler_old,Compiler_new)
os.system("make -f makefile.tmp")
os.system("rm -f makefile.tmp")
os.chdir("../../utilities")
os.system("make clean")
print("install utilities ...")
replace_text("./makefile","./makefile.tmp",Compiler_old,Compiler_new)
os.system("make -f makefile.tmp clean")
os.system("make -f makefile.tmp")
os.system("rm -f makefile.tmp")
os.system("rm -f *.o")
