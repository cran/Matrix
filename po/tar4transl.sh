#!/bin/bash
cd `dirname $0`/..
if [ -d po ]
then tar cfvz Matrix_po.tar.gz --exclude='*en@quot.po' po/*.pot po/*.po po/update.log
else '** Error in'"'$0': No './po' subdirectory in `pwd`."
fi
