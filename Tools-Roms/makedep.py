#!/usr/bin/env python

# usage: makedep.py $(DEP_FILE) $(OBJ_DIR) $(SRC_DIR) [$(SRC_DIR2)]

# Generate $DEP_FILE in $OBJ_DIR (arguments 1 and 2, respectively)
# Read in every file in $SRC_DIR and $SRC_DIR2 (arguments 3 and 4)
# Only depend on modules located in $SRC_DIR or $SRC_DIR2

import os, sys, re, logging
logger = logging.getLogger(__name__)
logging.basicConfig(format='(makedep.py): %(message)s', level=logging.DEBUG)

try:
  dep_file = sys.argv[1]
except:
  dep_file = "depends.d"

try:
  obj_dir = sys.argv[2]
except:
  obj_dir = '.'

try:
  src_dir = sys.argv[3]
except:
  src_dir = '.'

try:
  src_dir2 = sys.argv[4]
except:
  src_dir2 = src_dir

try:
  inc_dir = sys.argv[5]
  files_in_inc_dir = os.listdir(inc_dir)
except:
  inc_dir = 'NONE'

fout = open(dep_file, 'w')
files_in_src_dir =  os.listdir(src_dir)
if src_dir != src_dir2:
  files_in_src_dir.extend(os.listdir(src_dir2))

for src_file in files_in_src_dir:
#for src_file in ['diagnostics.F',]:
  file_name, file_ext = os.path.splitext(src_file)
  if file_ext in ['.F90','.F','.opt']:
    try:
      fin = open(os.path.join(src_dir, src_file),"r")
    except:
      fin = open(os.path.join(src_dir2, src_file),"r")

    # (1) dependency list from current file should be empty
    depends = ['']
    # the file, then the headers it includes (and the headers they include), in order
    to_scan = [fin]
    scanned_h = set()
    while to_scan:
      f = to_scan.pop(0)
      for line in f:
        # (2) a "use" statement (case insensitive): "use module, only : subroutine"
        if re.match('^ *[Uu][Ss][Ee]',line):
          line_array = line.split()
          try:
            file_used = line_array[1].split(',')[0]
            if (file_used+'.F' in files_in_src_dir) or (file_used+'.F90' in files_in_src_dir):
              if file_used not in depends:
                depends.append(file_used)
          except:
            print('something went screwy with '+file_name+' on line '+line)
        # (3) an include: #include "X.h", also with blanks after the # (# include "X.h")
        else:
          m = re.match(r'^ *# *[iI][nN][cC][lL][uU][dD][eE] *"([^"]+)"',line)
          if m:
            file_used = m.group(1)
            if file_used in files_in_src_dir:
              if file_used not in depends:
                depends.append(file_used)
              # (4) the header's own includes and uses are dependencies too
              if file_used.endswith('.h') and file_used not in scanned_h:
                scanned_h.add(file_used)
                for d in (src_dir, src_dir2):
                  if os.path.isfile(os.path.join(d, file_used)):
                    with open(os.path.join(d, file_used), 'r') as fh:
                      to_scan.append(fh.readlines())
                    break
################################################################################
    DEPSTR=file_name+'.o : '+src_file+' '+\
               ''.join([(depends[i]+'.o ') for i in range(1,len(depends))])
    DEPSTR=DEPSTR.replace('.opt.o','.opt')
    DEPSTR=DEPSTR.replace('.h.o','.h')
    DEPSTR=DEPSTR+'\n'
    fout.write(DEPSTR)
    fin.close
fout.close()
