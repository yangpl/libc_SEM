#!/bin/bash

#------clean tex generated files
find . -name '*.aux'|xargs rm -rf
find . -name '*.lof'|xargs rm -rf
find . -name '*.dvi'|xargs rm -rf
find . -name '*.log'|xargs rm -rf
find . -name '*.toc'|xargs rm -rf
find . -name '*.bbl'|xargs rm -rf
find . -name '*.blg'|xargs rm -rf
find . -name '*.out'|xargs rm -rf
find . -name '*.ttt'|xargs rm -rf
find . -name '*.nav'|xargs rm -rf
find . -name '*.snm'|xargs rm -rf
find . -name '*.thm'|xargs rm -rf
find . -name '*.soc'|xargs rm -rf
find . -name '*.backup'|xargs rm -rf
find . -name '*~'|xargs rm -rf

#------clean intermediate compilation files
find . -name '*.o' | xargs rm -rf
#find . -name '*.bin' | xargs rm -rf
find . -name '*.ps' | xargs rm -rf
