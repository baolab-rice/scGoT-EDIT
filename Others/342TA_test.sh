#!/bin/bash
# -o -type l -o -type p -o -type c -o -type b -o -type s
IFS=$'\n' read -d '' -r -a file_list < <(find . -type f -o -type f)

echo ${file_list}

# Loop through each file name
for file_name in "${file_list[@]}"
do
  # Print the file name
  echo "File name: $file_name"
done