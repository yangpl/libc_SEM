#!/bin/sh

rm *.ps
#color map
# red white blue: wrgb=1.0,0,0 grgb=1.0,1.0,1.0 brgb=0,0,1.0
# white red blue: wrgb=1.0,1.0,1.0 grgb=1.0,0.0,0.0 brgb=0,0,1.0
# blue red white: wrgb=0.0,0.0,1.0 grgb=1.0,0.0,0.0 brgb=1.0,1.0,1.0
# red green blue: wrgb=1.0,0,0 grgb=0,1.0,0 brgb=0,0,1.0
# orange light-blue green: wrgb=1.0,.5,0 grgb=0,.7,1.0 brgb=0,1.0,0
# red light-blue dark blue: wrgb=0.0,0,1.0 grgb=0,1.0,1.0 brgb=0,0,1.0
#cmap='wrgb=1.0,0,0 grgb=1.0,1.0,1.0 brgb=0,0,1.0'

mysize='height=5 width=6'
mylegend='legend=1 lheight=5 lstyle=vertright'
#"wc -l topo.txt" to see how many pairs of data points to define topography
# psimage < uz.bin n1=241 d1=6 d2=6.4 curve=topo.txt npair=65 curvedash=0 $mysize $cmap label1='Z (m)' label2='X (m)' title='Uz' $mylegend perc=99 >uz.ps # lbeg=8.88067e-11 lend=-8.88067e-11
# psimage < ux.bin n1=241 d1=6 d2=6.4 curve=topo.txt npair=65 curvedash=0 $mysize $cmap label1='Z (m)' label2='X (m)' title='Ux' $mylegend perc=99 >ux.ps # lbeg=4.44447e-11 lend=-4.44447e-11
# psmerge in=uz.ps translate=0,0 in=ux.ps translate=8,0 > displacement_elastic.ps

psimage < uz_new.bin n1=241 d1=6 d2=6.4 curve=topo.txt npair=65 curvedash=0 $mysize $cmap label1='Z (m)' label2='X (m)' title='Uz' $mylegend perc=99 >uz.ps # lbeg=8.88067e-11 lend=-8.88067e-11
psimage < ux_new.bin n1=241 d1=6 d2=6.4 curve=topo.txt npair=65 curvedash=0 $mysize $cmap label1='Z (m)' label2='X (m)' title='Ux' $mylegend perc=99 >ux.ps # lbeg=4.44447e-11 lend=-4.44447e-11
psmerge in=uz.ps translate=0,0 in=ux.ps translate=8,0 > displacement_elastic.ps

# psimage < uz_visco.bin n1=501 d1=6 d2=6.4 curve=topo.txt npair=65 curvedash=0 $mysize $cmap label1='Z (m)' label2='X (m)' title='Uz' $mylegend >uz_visco.ps #lbeg=7.67289e-11 lend=-7.67289e-11
# psimage < ux_visco.bin n1=501 d1=6 d2=6.4 curve=topo.txt npair=65 curvedash=0 $mysize $cmap label1='Z (m)' label2='X (m)' title='Ux' $mylegend >ux_visco.ps #lbeg=3.80137e-11 lend=-3.80137e-11
# psmerge in=uz_visco.ps translate=0,0 in=ux.ps translate=8,0 > displacement_viscoelastic.ps
