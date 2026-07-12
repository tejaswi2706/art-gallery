#!/bin/bash

if [[ ! -x "$0" ]]; then
    chmod +x "$0"
fi

if [ "$#" -ne 1 ]; then
    echo "Usage: ./test.sh <input_file>"
    exit 1
fi

INPUT_FILE=$1
EXEC=code

g++ code.cpp -o $EXEC
if [ $? -ne 0 ]; then
    echo "Compilation failed"
    exit 1
fi

./$EXEC < "$INPUT_FILE" > output.txt

python3 visualize.py