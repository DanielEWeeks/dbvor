set -x

elyxer.py --numberfoot --marginfoot --embedcss dbVOR.css dbVORtutorial.lyx dbVORtutorial.panel.html

elyxer.py --tocfor dbVORtutorial.panel.html --css docs/toc.css --target contents dbVORtutorial.lyx dbVORtutorial.toc.html

sed -e "s/>Subsubsection/>/" -e "s/>Subsection/>/" -e "s/>Section/>/" <dbVORtutorial.toc.html >dbVORtutorial.navigation.html
