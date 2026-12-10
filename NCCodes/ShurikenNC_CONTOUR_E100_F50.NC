; This is a star-shaped path with four spikes with outer vertices on a circle with radius with R=20
; and inner vertices on circle with radius R=10. The name was chosen because the path resembles the
; japanese throwing star.
#HSC OFF
#HSC ON [ CONTERROR 0.10] 
G01 X+000.000 Y+000.000 F50000
G01 X-012.929 Y+007.071
G01 X-020.000 Y+020.000
G01 X-027.071 Y+007.071
G01 X-040.000 Y+000.000
G01 X-027.071 Y-007.071
G01 X-020.000 Y-020.000
G01 X-012.929 Y-007.071
G01 X+000.000 Y+000.000
G01 X+000.001 Y+000.001 F1
V.PLC.SAVETRACE=1
M30
