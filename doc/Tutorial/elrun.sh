set -x

elyxer.py --numberfoot --marginfoot --embedcss dbVOR.css dbVORtutorial.lyx dbVORtutorial.html

elyxer.py --tocfor dbVORtutorial.html --css docs/toc.css --target contents dbVORtutorial.lyx dbVORtutorial.toc.html

sed -e "s/>Subsubsection/>/" -e "s/>Subsection/>/" -e "s/>Section/>/" <dbVORtutorial.toc.html >dbVORtutorial.tock.html
