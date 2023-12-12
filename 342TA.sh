#!/bin/bash

# List all file names in the folder
IFS=$'\n' read -d '' -r -a file_list < <(find . -type f)

# Loop through each file name

title="BIOE342-Spring2023-Poster-Final-Stats-"

#  Student-Developed Experiment Proposal - Final  Student-Developed Experiment Proposal - Draft Result Slide Graph Regrade Poster - Draft Poster - Final

# BIOE342-Spring2023-LabNotebookPagesDay7-2-Ghayour,Mina.pdf
# BIOE342-Spring2023-LabNotebookPagesDay7-3-Ghayour,Mina.pdf
# BIOE342-Spring2023-LabNotebookPagesDay7-2-Kakanuru,Sathvik.pdf
# BIOE342-Spring2023-LabNotebookPagesDay7-3-Kakanuru,Sathvik.pdf





for file_name in "${file_list[@]}"
do
    if [[ "$file_name" == *"agrawalanushka"*".pdf" ]]
        then  
            echo $file_name
            name="Agrawal,Anushka.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"antonerica"*".pdf" ]]
        then  
            echo $file_name
            name="Anton,Erica.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"asimfaraz"*".pdf" ]]
        then  
            echo $file_name
            name="Asim,Faraz.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"boniukethan"*".pdf" ]]
        then  
            echo $file_name
            name="Boniuk,Ethan.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"cantumelissa"*".pdf" ]]
        then  
            echo $file_name
            name="Cantu,Melissa.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"chabbiarchit"*".pdf" ]]
        then  
            echo $file_name
            name="Chabbi,Archit.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"chanrichard"*".pdf" ]]
        then  
            echo $file_name
            name="Chan,Richard.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"cookharlan"*".pdf" ]]
        then  
            echo $file_name
            name="Cook,Harlan.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"ghayourmina"*".pdf" ]]
        then  
            echo $file_name
            name="Ghayour,Mina.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"heeterrobert"*".pdf" ]]
        then  
            echo $file_name
            name="Heeter,Robert.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"humphreychristine"*".pdf" ]]
        then  
            echo $file_name
            name="Humphrey,Christine.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"impelmankatie"*".pdf" ]]
        then  
            echo $file_name
            name="Impelman,Katie.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"kakanurusathvik"*".pdf" ]]
        then  
            echo $file_name
            name="Kakanuru,Sathvik.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"kingsleygriffin"*".pdf" ]]
        then  
            echo $file_name
            name="Kingsley,Griffin.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"kutcherthomas"*".pdf" ]]
        then  
            echo $file_name
            name="Kutcher,Thomas.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"leerachel"*".pdf" ]]
        then  
            echo $file_name
            name="Lee,Rachel.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"likevin"*".pdf" ]]
        then  
            echo $file_name
            name="Li,Kevin.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"lingineniananya"*".pdf" ]]
        then  
            echo $file_name
            name="Lingineni,Ananya.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"liuvicky"*".pdf" ]]
        then  
            echo $file_name
            name="Liu,Vickey.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"majetishreya"*".pdf" ]]
        then  
            echo $file_name
            name="Majeti,Shreya.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"mcamisemily"*".pdf" ]]
        then  
            echo $file_name
            name="MacAmis,Emily.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"melendezmason"*".pdf" ]]
        then  
            echo $file_name
            name="Melendez,Mason.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"mischlichkate"*".pdf" ]]
        then  
            echo $file_name
            name="Mischlich,Kate.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"ortegagiménezpaula"*".pdf" ]]
        then  
            echo $file_name
            name="OrtegaGiménez,Paula.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"ortegavale"*".pdf" ]]
        then  
            echo $file_name
            name="Ortega,Vale.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"parksarah"*".pdf" ]]
        then  
            echo $file_name
            name="Park,Sarah.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"parmeswaranmaneesh"*".pdf" ]]
        then  
            echo $file_name
            name="Parmeswaran,Maneesh.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"prasannasahana"*".pdf" ]]
        then  
            echo $file_name
            name="Prasanna,Sahana.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"saenzvidal"*".pdf" ]]
        then  
            echo $file_name
            name="Saenz,Vidal.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"samrakian"*".pdf" ]]
        then  
            echo $file_name
            name="Samra,Kian.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"yusunny"*".pdf" ]]
        then  
            echo $file_name
            name="Yu,Sunny.pdf"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"zhengvivian"*".pdf" ]]
        then  
            echo $file_name
            name="Zheng,Vivian.pdf"
            cp "$file_name" "$title$name"
    fi

    if [[ "$file_name" == *"agrawalanushka"*".jpg" ]]
        then  
            echo $file_name
            name="Agrawal,Anushka.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"antonerica"*".jpg" ]]
        then  
            echo $file_name
            name="Anton,Erica.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"asimfaraz"*".jpg" ]]
        then  
            echo $file_name
            name="Asim,Faraz.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"boniukethan"*".jpg" ]]
        then  
            echo $file_name
            name="Boniuk,Ethan.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"cantumelissa"*".jpg" ]]
        then  
            echo $file_name
            name="Cantu,Melissa.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"chabbiarchit"*".jpg" ]]
        then  
            echo $file_name
            name="Chabbi,Archit.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"chanrichard"*".jpg" ]]
        then  
            echo $file_name
            name="Chan,Richard.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"cookharlan"*".jpg" ]]
        then  
            echo $file_name
            name="Cook,Harlan.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"ghayourmina"*".jpg" ]]
        then  
            echo $file_name
            name="Ghayour,Mina.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"heeterrobert"*".jpg" ]]
        then  
            echo $file_name
            name="Heeter,Robert.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"humphreychristine"*".jpg" ]]
        then  
            echo $file_name
            name="Humphrey,Christine.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"impelmankatie"*".jpg" ]]
        then  
            echo $file_name
            name="Impelman,Katie.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"kakanurusathvik"*".jpg" ]]
        then  
            echo $file_name
            name="Kakanuru,Sathvik.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"kingsleygriffin"*".jpg" ]]
        then  
            echo $file_name
            name="Kingsley,Griffin.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"kutcherthomas"*".jpg" ]]
        then  
            echo $file_name
            name="Kutcher,Thomas.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"leerachel"*".jpg" ]]
        then  
            echo $file_name
            name="Lee,Rachel.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"likevin"*".jpg" ]]
        then  
            echo $file_name
            name="Li,Kevin.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"lingineniananya"*".jpg" ]]
        then  
            echo $file_name
            name="Lingineni,Ananya.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"liuvicky"*".jpg" ]]
        then  
            echo $file_name
            name="Liu,Vickey.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"majetishreya"*".jpg" ]]
        then  
            echo $file_name
            name="Majeti,Shreya.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"mcamisemily"*".jpg" ]]
        then  
            echo $file_name
            name="MacAmis,Emily.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"melendezmason"*".jpg" ]]
        then  
            echo $file_name
            name="Melendez,Mason.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"mischlichkate"*".jpg" ]]
        then  
            echo $file_name
            name="Mischlich,Kate.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"ortegagiménezpaula"*".jpg" ]]
        then  
            echo $file_name
            name="OrtegaGiménez,Paula.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"ortegavale"*".jpg" ]]
        then  
            echo $file_name
            name="Ortega,Vale.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"parksarah"*".jpg" ]]
        then  
            echo $file_name
            name="Park,Sarah.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"parmeswaranmaneesh"*".jpg" ]]
        then  
            echo $file_name
            name="Parmeswaran,Maneesh.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"prasannasahana"*".jpg" ]]
        then  
            echo $file_name
            name="Prasanna,Sahana.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"saenzvidal"*".jpg" ]]
        then  
            echo $file_name
            name="Saenz,Vidal.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"samrakian"*".jpg" ]]
        then  
            echo $file_name
            name="Samra,Kian.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"yusunny"*".jpg" ]]
        then  
            echo $file_name
            name="Yu,Sunny.jpg"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"zhengvivian"*".jpg" ]]
        then  
            echo $file_name
            name="Zheng,Vivian.jpg"
            cp "$file_name" "$title$name"
    fi

    if [[ "$file_name" == *"agrawalanushka"*".docx" ]]
        then  
            echo $file_name
            name="Agrawal,Anushka.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"antonerica"*".docx" ]]
        then  
            echo $file_name
            name="Anton,Erica.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"asimfaraz"*".docx" ]]
        then  
            echo $file_name
            name="Asim,Faraz.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"boniukethan"*".docx" ]]
        then  
            echo $file_name
            name="Boniuk,Ethan.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"cantumelissa"*".docx" ]]
        then  
            echo $file_name
            name="Cantu,Melissa.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"chabbiarchit"*".docx" ]]
        then  
            echo $file_name
            name="Chabbi,Archit.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"chanrichard"*".docx" ]]
        then  
            echo $file_name
            name="Chan,Richard.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"cookharlan"*".docx" ]]
        then  
            echo $file_name
            name="Cook,Harlan.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"ghayourmina"*".docx" ]]
        then  
            echo $file_name
            name="Ghayour,Mina.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"heeterrobert"*".docx" ]]
        then  
            echo $file_name
            name="Heeter,Robert.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"humphreychristine"*".docx" ]]
        then  
            echo $file_name
            name="Humphrey,Christine.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"impelmankatie"*".docx" ]]
        then  
            echo $file_name
            name="Impelman,Katie.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"kakanurusathvik"*".docx" ]]
        then  
            echo $file_name
            name="Kakanuru,Sathvik.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"kingsleygriffin"*".docx" ]]
        then  
            echo $file_name
            name="Kingsley,Griffin.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"kutcherthomas"*".docx" ]]
        then  
            echo $file_name
            name="Kutcher,Thomas.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"leerachel"*".docx" ]]
        then  
            echo $file_name
            name="Lee,Rachel.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"likevin"*".docx" ]]
        then  
            echo $file_name
            name="Li,Kevin.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"lingineniananya"*".docx" ]]
        then  
            echo $file_name
            name="Lingineni,Ananya.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"liuvicky"*".docx" ]]
        then  
            echo $file_name
            name="Liu,Vickey.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"majetishreya"*".docx" ]]
        then  
            echo $file_name
            name="Majeti,Shreya.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"mcamisemily"*".docx" ]]
        then  
            echo $file_name
            name="MacAmis,Emily.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"melendezmason"*".docx" ]]
        then  
            echo $file_name
            name="Melendez,Mason.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"mischlichkate"*".docx" ]]
        then  
            echo $file_name
            name="Mischlich,Kate.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"ortegagiménezpaula"*".docx" ]]
        then  
            echo $file_name
            name="OrtegaGiménez,Paula.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"ortegavale"*".docx" ]]
        then  
            echo $file_name
            name="Ortega,Vale.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"parksarah"*".docx" ]]
        then  
            echo $file_name
            name="Park,Sarah.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"parmeswaranmaneesh"*".docx" ]]
        then  
            echo $file_name
            name="Parmeswaran,Maneesh.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"prasannasahana"*".docx" ]]
        then  
            echo $file_name
            name="Prasanna,Sahana.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"saenzvidal"*".docx" ]]
        then  
            echo $file_name
            name="Saenz,Vidal.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"samrakian"*".docx" ]]
        then  
            echo $file_name
            name="Samra,Kian.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"yusunny"*".docx" ]]
        then  
            echo $file_name
            name="Yu,Sunny.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"zhengvivian"*".docx" ]]
        then  
            echo $file_name
            name="Zheng,Vivian.docx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"agrawalanushka"*".pptx" ]]
        then  
            echo $file_name
            name="Agrawal,Anushka.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"antonerica"*".pptx" ]]
        then  
            echo $file_name
            name="Anton,Erica.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"asimfaraz"*".pptx" ]]
        then  
            echo $file_name
            name="Asim,Faraz.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"boniukethan"*".pptx" ]]
        then  
            echo $file_name
            name="Boniuk,Ethan.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"cantumelissa"*".pptx" ]]
        then  
            echo $file_name
            name="Cantu,Melissa.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"chabbiarchit"*".pptx" ]]
        then  
            echo $file_name
            name="Chabbi,Archit.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"chanrichard"*".pptx" ]]
        then  
            echo $file_name
            name="Chan,Richard.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"cookharlan"*".pptx" ]]
        then  
            echo $file_name
            name="Cook,Harlan.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"ghayourmina"*".pptx" ]]
        then  
            echo $file_name
            name="Ghayour,Mina.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"heeterrobert"*".pptx" ]]
        then  
            echo $file_name
            name="Heeter,Robert.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"humphreychristine"*".pptx" ]]
        then  
            echo $file_name
            name="Humphrey,Christine.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"impelmankatie"*".pptx" ]]
        then  
            echo $file_name
            name="Impelman,Katie.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"kakanurusathvik"*".pptx" ]]
        then  
            echo $file_name
            name="Kakanuru,Sathvik.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"kingsleygriffin"*".pptx" ]]
        then  
            echo $file_name
            name="Kingsley,Griffin.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"kutcherthomas"*".pptx" ]]
        then  
            echo $file_name
            name="Kutcher,Thomas.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"leerachel"*".pptx" ]]
        then  
            echo $file_name
            name="Lee,Rachel.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"likevin"*".pptx" ]]
        then  
            echo $file_name
            name="Li,Kevin.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"lingineniananya"*".pptx" ]]
        then  
            echo $file_name
            name="Lingineni,Ananya.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"liuvicky"*".pptx" ]]
        then  
            echo $file_name
            name="Liu,Vickey.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"majetishreya"*".pptx" ]]
        then  
            echo $file_name
            name="Majeti,Shreya.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"mcamisemily"*".pptx" ]]
        then  
            echo $file_name
            name="MacAmis,Emily.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"melendezmason"*".pptx" ]]
        then  
            echo $file_name
            name="Melendez,Mason.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"mischlichkate"*".pptx" ]]
        then  
            echo $file_name
            name="Mischlich,Kate.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"ortegagiménezpaula"*".pptx" ]]
        then  
            echo $file_name
            name="OrtegaGiménez,Paula.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"ortegavale"*".pptx" ]]
        then  
            echo $file_name
            name="Ortega,Vale.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"parksarah"*".pptx" ]]
        then  
            echo $file_name
            name="Park,Sarah.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"parmeswaranmaneesh"*".pptx" ]]
        then  
            echo $file_name
            name="Parmeswaran,Maneesh.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"prasannasahana"*".pptx" ]]
        then  
            echo $file_name
            name="Prasanna,Sahana.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"saenzvidal"*".pptx" ]]
        then  
            echo $file_name
            name="Saenz,Vidal.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"samrakian"*".pptx" ]]
        then  
            echo $file_name
            name="Samra,Kian.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"yusunny"*".pptx" ]]
        then  
            echo $file_name
            name="Yu,Sunny.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"zhengvivian"*".pptx" ]]
        then  
            echo $file_name
            name="Zheng,Vivian.pptx"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"agrawalanushka"*".png" ]]
        then  
            echo $file_name
            name="Agrawal,Anushka.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"antonerica"*".png" ]]
        then  
            echo $file_name
            name="Anton,Erica.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"asimfaraz"*".png" ]]
        then  
            echo $file_name
            name="Asim,Faraz.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"boniukethan"*".png" ]]
        then  
            echo $file_name
            name="Boniuk,Ethan.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"cantumelissa"*".png" ]]
        then  
            echo $file_name
            name="Cantu,Melissa.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"chabbiarchit"*".png" ]]
        then  
            echo $file_name
            name="Chabbi,Archit.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"chanrichard"*".png" ]]
        then  
            echo $file_name
            name="Chan,Richard.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"cookharlan"*".png" ]]
        then  
            echo $file_name
            name="Cook,Harlan.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"ghayourmina"*".png" ]]
        then  
            echo $file_name
            name="Ghayour,Mina.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"heeterrobert"*".png" ]]
        then  
            echo $file_name
            name="Heeter,Robert.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"humphreychristine"*".png" ]]
        then  
            echo $file_name
            name="Humphrey,Christine.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"impelmankatie"*".png" ]]
        then  
            echo $file_name
            name="Impelman,Katie.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"kakanurusathvik"*".png" ]]
        then  
            echo $file_name
            name="Kakanuru,Sathvik.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"kingsleygriffin"*".png" ]]
        then  
            echo $file_name
            name="Kingsley,Griffin.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"kutcherthomas"*".png" ]]
        then  
            echo $file_name
            name="Kutcher,Thomas.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"leerachel"*".png" ]]
        then  
            echo $file_name
            name="Lee,Rachel.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"likevin"*".png" ]]
        then  
            echo $file_name
            name="Li,Kevin.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"lingineniananya"*".png" ]]
        then  
            echo $file_name
            name="Lingineni,Ananya.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"liuvicky"*".png" ]]
        then  
            echo $file_name
            name="Liu,Vickey.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"majetishreya"*".png" ]]
        then  
            echo $file_name
            name="Majeti,Shreya.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"mcamisemily"*".png" ]]
        then  
            echo $file_name
            name="MacAmis,Emily.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"melendezmason"*".png" ]]
        then  
            echo $file_name
            name="Melendez,Mason.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"mischlichkate"*".png" ]]
        then  
            echo $file_name
            name="Mischlich,Kate.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"ortegagiménezpaula"*".png" ]]
        then  
            echo $file_name
            name="OrtegaGiménez,Paula.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"ortegavale"*".png" ]]
        then  
            echo $file_name
            name="Ortega,Vale.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"parksarah"*".png" ]]
        then  
            echo $file_name
            name="Park,Sarah.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"parmeswaranmaneesh"*".png" ]]
        then  
            echo $file_name
            name="Parmeswaran,Maneesh.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"prasannasahana"*".png" ]]
        then  
            echo $file_name
            name="Prasanna,Sahana.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"saenzvidal"*".png" ]]
        then  
            echo $file_name
            name="Saenz,Vidal.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"samrakian"*".png" ]]
        then  
            echo $file_name
            name="Samra,Kian.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"yusunny"*".png" ]]
        then  
            echo $file_name
            name="Yu,Sunny.png"
            cp "$file_name" "$title$name"
    fi
    if [[ "$file_name" == *"zhengvivian"*".png" ]]
        then  
            echo $file_name
            name="Zheng,Vivian.png"
            cp "$file_name" "$title$name"
    fi
done