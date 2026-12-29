### Abstract @441\nAbstract
The Brazilian test is probably the most widely accepted method for estimating the tensile strength of brittle materials due
to its simplicity in sample preparation and ease of testing. However, despite its widespread use, various shortcomings have
been noted since its introduction in the early 1940s. Overlooking these ﬂaws has been shown to result in inaccuracies when
determining the tensile strength of a given material. This study employs discrete element numerical simulations to explore
some of these shortcomings in detail, with a particular interest in the loading platen curvature and stress distribution within
the Brazilian disc and their impacts on the process of crack initiation and propagation. Micro-properties of the bonded particle
model were ﬁrst calibrated for a typical brittle material under different loading conditions. Loading platens with different
jaw curvatures (disc-to-jaw curvature ratio in the range of 0 to 0.8) were simulated and the cracking mechanism inside the
Brazilian disc was investigated. Results show that for curvature ratios less than 0.67, cracks are almost always generated in the
vicinity of loading platens. When the curvature ratio approaches 0.8, tensile cracks initiate from the disc centre possibly due
to the longer contact length available. A sensitivity analysis on the effect of disc and loading platen parameters was further
conducted and it was found that particle and bond modulus, wall modulus, and particle & bond normal/shear stiffness are the
key parameters controlling the transition of the crack initiation point from underneath of loading platens to the disc centre.
Keywords Tensile Strength · Brazilian Test · Jaw Curvature · Crack initiation · Bonded Particle Model
1 Introduction
The tensile strength of brittle materials is of great importance
in several mining and civil engineering applications, such
as rock blasting and fragmentation, slope stability, damage
zone around mining openings, geothermal energy extraction,
hydraulic fracturing and caprock failure. Around under-
ground openings tensile damage may play dominant roles
in development and progressive damages [1]. Determining
the tensile strength of geomaterials has been a longstanding
challenge for mining and rock engineers for decades. Direct
measurement of this critical strength property has proven
B M. Bahaaddini
m.bahaaddini@ut.ac.ir
1
Department of Mining Engineering, Faculty of Engineering,
Shahid Bahonar University of Kerman, Kerman, Iran
2
School of Mining Engineering, College of Engineering,
University of Tehran, Tehran, Iran
3
School of Civil Engineering, The University of Queensland,
Brisbane, Australia
difﬁcult in practice, primarily due to challenges in sample
preparation and conducting accurate tests on brittle rock-like
materials.
Various methods have been devised to instead indirectly
assess the tensile strength of brittle and semi-brittle solids,
with the Brazilian test method emerging as the most favoured
test. The popularity of the Brazilian test primarily stems
from its straightforward sample preparation and its use of
compression-based loading conditions. The method was pre-
sented by Carneiro [2] and Akazawa [3] in the early 1940s,
but the validity of this approach has been questioned by many
sinceitsearlyintroductionincludingFairhurst[4],Hobbs[5],
Jaeger and Hoskins [6], Hudson [7], Hooper [8] and Hawkes
andMellor[9],amongstothers.Themostimportantcomment
refers to initiation of the tensile crack from the d\n\n\n### 1 Introduction @2187\n1 Introduction
The tensile strength of brittle materials is of great importance
in several mining and civil engineering applications, such
as rock blasting and fragmentation, slope stability, damage
zone around mining openings, geothermal energy extraction,
hydraulic fracturing and caprock failure. Around under-
ground openings tensile damage may play dominant roles
in development and progressive damages [1]. Determining
the tensile strength of geomaterials has been a longstanding
challenge for mining and rock engineers for decades. Direct
measurement of this critical strength property has proven
B M. Bahaaddini
m.bahaaddini@ut.ac.ir
1
Department of Mining Engineering, Faculty of Engineering,
Shahid Bahonar University of Kerman, Kerman, Iran
2
School of Mining Engineering, College of Engineering,
University of Tehran, Tehran, Iran
3
School of Civil Engineering, The University of Queensland,
Brisbane, Australia
difﬁcult in practice, primarily due to challenges in sample
preparation and conducting accurate tests on brittle rock-like
materials.
Various methods have been devised to instead indirectly
assess the tensile strength of brittle and semi-brittle solids,
with the Brazilian test method emerging as the most favoured
test. The popularity of the Brazilian test primarily stems
from its straightforward sample preparation and its use of
compression-based loading conditions. The method was pre-
sented by Carneiro [2] and Akazawa [3] in the early 1940s,
but the validity of this approach has been questioned by many
sinceitsearlyintroductionincludingFairhurst[4],Hobbs[5],
Jaeger and Hoskins [6], Hudson [7], Hooper [8] and Hawkes
andMellor[9],amongstothers.Themostimportantcomment
refers to initiation of the tensile crack from the disc centre.
According to the ASTM [10] and the ISRM standards [11],
the applied diagonal compressive load (a line with a minimal
contact width) at the point of failure can be used to determine
the tensile strength of rock material according to Eq. 1:
σt  2P
π Dt  0.636 P
Dt
(1)
123
\n===== PAGE 2/21 =====\n1862
Computational Particle Mechanics (2025) 12:1861–1881
where P is the applied load at the failure point, D and t are
the diameter and thickness of the disc, respectively.
To provide a valid estimate of the tensile strength in the
Brazilian test, it is vital to understand the stress distribution
and mechanism of crack initiation inside a Brazilian sample.
Some efforts have been made to eliminate the stress concen-
tration at the loading points and enforce the crack to initiate
at the disc centre. Such attempts include the use of ﬂattened
Brazilian discs [12, 13], platens having identical curvature
of the disc [14, 15], different types of spacers between platen
and disc [16, 17], and incurved Brazilian disc [18]. How-
ever, further validation of these methods is still required when
applied to different types of brittle materials. Additionally,
challenges in sample preparation pose another limitation for
most of these approaches.
Previous studies on the stress distribution and failure
mechanism in Brazilian tests can be divided into three main
categories: analytical, experimental and numerical mod-
elling. Hondros [19] developed an analytical solution, based
on plane stress condition, to calculate the radial and tan-
gential stresses inside a Brazilian disc subjected to uniform
pressure distribution on a short strip on the circumference
of the sample. In addition, other researchers also tried to
consider differen\n\n\n### Introduction @2189\nIntroduction
The tensile strength of brittle materials is of great importance
in several mining and civil engineering applications, such
as rock blasting and fragmentation, slope stability, damage
zone around mining openings, geothermal energy extraction,
hydraulic fracturing and caprock failure. Around under-
ground openings tensile damage may play dominant roles
in development and progressive damages [1]. Determining
the tensile strength of geomaterials has been a longstanding
challenge for mining and rock engineers for decades. Direct
measurement of this critical strength property has proven
B M. Bahaaddini
m.bahaaddini@ut.ac.ir
1
Department of Mining Engineering, Faculty of Engineering,
Shahid Bahonar University of Kerman, Kerman, Iran
2
School of Mining Engineering, College of Engineering,
University of Tehran, Tehran, Iran
3
School of Civil Engineering, The University of Queensland,
Brisbane, Australia
difﬁcult in practice, primarily due to challenges in sample
preparation and conducting accurate tests on brittle rock-like
materials.
Various methods have been devised to instead indirectly
assess the tensile strength of brittle and semi-brittle solids,
with the Brazilian test method emerging as the most favoured
test. The popularity of the Brazilian test primarily stems
from its straightforward sample preparation and its use of
compression-based loading conditions. The method was pre-
sented by Carneiro [2] and Akazawa [3] in the early 1940s,
but the validity of this approach has been questioned by many
sinceitsearlyintroductionincludingFairhurst[4],Hobbs[5],
Jaeger and Hoskins [6], Hudson [7], Hooper [8] and Hawkes
andMellor[9],amongstothers.Themostimportantcomment
refers to initiation of the tensile crack from the disc centre.
According to the ASTM [10] and the ISRM standards [11],
the applied diagonal compressive load (a line with a minimal
contact width) at the point of failure can be used to determine
the tensile strength of rock material according to Eq. 1:
σt  2P
π Dt  0.636 P
Dt
(1)
123
\n===== PAGE 2/21 =====\n1862
Computational Particle Mechanics (2025) 12:1861–1881
where P is the applied load at the failure point, D and t are
the diameter and thickness of the disc, respectively.
To provide a valid estimate of the tensile strength in the
Brazilian test, it is vital to understand the stress distribution
and mechanism of crack initiation inside a Brazilian sample.
Some efforts have been made to eliminate the stress concen-
tration at the loading points and enforce the crack to initiate
at the disc centre. Such attempts include the use of ﬂattened
Brazilian discs [12, 13], platens having identical curvature
of the disc [14, 15], different types of spacers between platen
and disc [16, 17], and incurved Brazilian disc [18]. How-
ever, further validation of these methods is still required when
applied to different types of brittle materials. Additionally,
challenges in sample preparation pose another limitation for
most of these approaches.
Previous studies on the stress distribution and failure
mechanism in Brazilian tests can be divided into three main
categories: analytical, experimental and numerical mod-
elling. Hondros [19] developed an analytical solution, based
on plane stress condition, to calculate the radial and tan-
gential stresses inside a Brazilian disc subjected to uniform
pressure distribution on a short strip on the circumference
of the sample. In addition, other researchers also tried to
consider different \n\n\n### Conclusion @34186\nConclusions
In this paper, the effect of jaw curvature ratios on the failure
mechanism and stress distribution inside the Brazilian disc
was investigated using the bonded particle model. First, the
micro-properties of the BPM were calibrated using experi-
mental tests undertaken on a typical brittle material. Then,
the validity of the numerical model was investigated using
analytical models which showed the ability of the numerical
model to measure the stress state inside the Brazilian disc.
Brazilian discs having jaw curvature ratios in the range of 0
to 0.8 were simulated and the results showed that the increase
in curvature ratio results in the change of failure mechanism
from cracking under the loading platens to the central crack-
ing. In addition, the increase in the jaw curvature from 0.67
to 0.8 resulted in a signiﬁcant increase in the measured peak
strength. To explore how the mechanical properties of disc
and loading platens may affect the failure mechanism, a para-
metric study was carried out. The results showed that the FJ
tensile strength is the most effective parameter on the esti-
mated tensile strength and the crack initiation stress while the
FJ cohesion and the friction angle have no signiﬁcant effect
at different jaw curvatures. The particle and bond modulus
control the material deformability while they may not signiﬁ-
cantlyalter theestimatedtensilestress andthecrackinitiation
stress.Theincreaseinstiffnessratioleadstoaslightreduction
in the estimated tensile strength while no signiﬁcant effect
was observed on the crack initiation stress. Furthermore, it
wasfoundthatthefrictioncoefﬁcientoftheinterfacebetween
the disc and loading rim and the platten modulus have no sig-
niﬁcant effect on the estimated tensile strength and the crack
initiation stress, while the platten modulus may change the
failure mechanism.
123
\n===== PAGE 19/21 =====\nComputational Particle Mechanics (2025) 12:1861–1881
1879
Fig. 22 Effect of loading wall modulus on a the estimated tensile strength and b the crack initiation stress at the centre of the disc
Fig. 23 Effect of loading platten modulus on the cracking mechanism
Fig. 24 Effect of loading frame friction coefﬁcient on a the tensile strength and b the crack initiation stress at the centre of the disc
123
\n===== PAGE 20/21 =====\n1880
Computational Particle Mechanics (2025) 12:1861–1881
Declarations
Conﬂict of interests The authors declare that they have no known
competing ﬁnancial interests or personal relationships that could have
appeared to inﬂuence the work reported in this paper.
References
1. Han D, Zhu J, Leung Y-F (2022) Failure strength and fracture
characteristics of rock with discontinuity under indirect ten-
sion. Journal of Rock Mechanics and Geotechnical Engineering
14(6):1810–1822
2. Carneiro F, A new method to determine the tensile strength of con-
crete. Proceedings of the 5th meeting of the Brazilian Association
for Technical Rules 1943 p. 126–9
3. Akazawa T (1943) New test method for evaluating internal stress
due to compression of concrete (the splitting tension test)(part 1).
Journal of Japan Society of Civil Engineers 29:777–787
4. Fairhurst C, On the validity of the ‘Brazilian’test for brittle materi-
als. International Journal of Rock Mechanics and Mining Sciences
& Geomechanics Abstracts 1(4): p. 535–546; 1964. p. 535–46
5. Hobbs D (1965) An assessment of a technique for determining the
tensile strength of rock. Br J Appl Phys 16(2):259
6. Jaeger J, Hoskins E (19\n\n\n### Conclusions @34186\nConclusions
In this paper, the effect of jaw curvature ratios on the failure
mechanism and stress distribution inside the Brazilian disc
was investigated using the bonded particle model. First, the
micro-properties of the BPM were calibrated using experi-
mental tests undertaken on a typical brittle material. Then,
the validity of the numerical model was investigated using
analytical models which showed the ability of the numerical
model to measure the stress state inside the Brazilian disc.
Brazilian discs having jaw curvature ratios in the range of 0
to 0.8 were simulated and the results showed that the increase
in curvature ratio results in the change of failure mechanism
from cracking under the loading platens to the central crack-
ing. In addition, the increase in the jaw curvature from 0.67
to 0.8 resulted in a signiﬁcant increase in the measured peak
strength. To explore how the mechanical properties of disc
and loading platens may affect the failure mechanism, a para-
metric study was carried out. The results showed that the FJ
tensile strength is the most effective parameter on the esti-
mated tensile strength and the crack initiation stress while the
FJ cohesion and the friction angle have no signiﬁcant effect
at different jaw curvatures. The particle and bond modulus
control the material deformability while they may not signiﬁ-
cantlyalter theestimatedtensilestress andthecrackinitiation
stress.Theincreaseinstiffnessratioleadstoaslightreduction
in the estimated tensile strength while no signiﬁcant effect
was observed on the crack initiation stress. Furthermore, it
wasfoundthatthefrictioncoefﬁcientoftheinterfacebetween
the disc and loading rim and the platten modulus have no sig-
niﬁcant effect on the estimated tensile strength and the crack
initiation stress, while the platten modulus may change the
failure mechanism.
123
\n===== PAGE 19/21 =====\nComputational Particle Mechanics (2025) 12:1861–1881
1879
Fig. 22 Effect of loading wall modulus on a the estimated tensile strength and b the crack initiation stress at the centre of the disc
Fig. 23 Effect of loading platten modulus on the cracking mechanism
Fig. 24 Effect of loading frame friction coefﬁcient on a the tensile strength and b the crack initiation stress at the centre of the disc
123
\n===== PAGE 20/21 =====\n1880
Computational Particle Mechanics (2025) 12:1861–1881
Declarations
Conﬂict of interests The authors declare that they have no known
competing ﬁnancial interests or personal relationships that could have
appeared to inﬂuence the work reported in this paper.
References
1. Han D, Zhu J, Leung Y-F (2022) Failure strength and fracture
characteristics of rock with discontinuity under indirect ten-
sion. Journal of Rock Mechanics and Geotechnical Engineering
14(6):1810–1822
2. Carneiro F, A new method to determine the tensile strength of con-
crete. Proceedings of the 5th meeting of the Brazilian Association
for Technical Rules 1943 p. 126–9
3. Akazawa T (1943) New test method for evaluating internal stress
due to compression of concrete (the splitting tension test)(part 1).
Journal of Japan Society of Civil Engineers 29:777–787
4. Fairhurst C, On the validity of the ‘Brazilian’test for brittle materi-
als. International Journal of Rock Mechanics and Mining Sciences
& Geomechanics Abstracts 1(4): p. 535–546; 1964. p. 535–46
5. Hobbs D (1965) An assessment of a technique for determining the
tensile strength of rock. Br J Appl Phys 16(2):259
6. Jaeger J, Hoskins E (19\n\n\n### Results @1482\nResults show that for curvature ratios less than 0.67, cracks are almost always generated in the
vicinity of loading platens. When the curvature ratio approaches 0.8, tensile cracks initiate from the disc centre possibly due
to the longer contact length available. A sensitivity analysis on the effect of disc and loading platen parameters was further
conducted and it was found that particle and bond modulus, wall modulus, and particle & bond normal/shear stiffness are the
key parameters controlling the transition of the crack initiation point from underneath of loading platens to the disc centre.
Keywords Tensile Strength · Brazilian Test · Jaw Curvature · Crack initiation · Bonded Particle Model
1 Introduction
The tensile strength of brittle materials is of great importance
in several mining and civil engineering applications, such
as rock blasting and fragmentation, slope stability, damage
zone around mining openings, geothermal energy extraction,
hydraulic fracturing and caprock failure. Around under-
ground openings tensile damage may play dominant roles
in development and progressive damages [1]. Determining
the tensile strength of geomaterials has been a longstanding
challenge for mining and rock engineers for decades. Direct
measurement of this critical strength property has proven
B M. Bahaaddini
m.bahaaddini@ut.ac.ir
1
Department of Mining Engineering, Faculty of Engineering,
Shahid Bahonar University of Kerman, Kerman, Iran
2
School of Mining Engineering, College of Engineering,
University of Tehran, Tehran, Iran
3
School of Civil Engineering, The University of Queensland,
Brisbane, Australia
difﬁcult in practice, primarily due to challenges in sample
preparation and conducting accurate tests on brittle rock-like
materials.
Various methods have been devised to instead indirectly
assess the tensile strength of brittle and semi-brittle solids,
with the Brazilian test method emerging as the most favoured
test. The popularity of the Brazilian test primarily stems
from its straightforward sample preparation and its use of
compression-based loading conditions. The method was pre-
sented by Carneiro [2] and Akazawa [3] in the early 1940s,
but the validity of this approach has been questioned by many
sinceitsearlyintroductionincludingFairhurst[4],Hobbs[5],
Jaeger and Hoskins [6], Hudson [7], Hooper [8] and Hawkes
andMellor[9],amongstothers.Themostimportantcomment
refers to initiation of the tensile crack from the disc centre.
According to the ASTM [10] and the ISRM standards [11],
the applied diagonal compressive load (a line with a minimal
contact width) at the point of failure can be used to determine
the tensile strength of rock material according to Eq. 1:
σt  2P
π Dt  0.636 P
Dt
(1)
123
\n===== PAGE 2/21 =====\n1862
Computational Particle Mechanics (2025) 12:1861–1881
where P is the applied load at the failure point, D and t are
the diameter and thickness of the disc, respectively.
To provide a valid estimate of the tensile strength in the
Brazilian test, it is vital to understand the stress distribution
and mechanism of crack initiation inside a Brazilian sample.
Some efforts have been made to eliminate the stress concen-
tration at the loading points and enforce the crack to initiate
at the disc centre. Such attempts include the use of ﬂattened
Brazilian discs [12, 13], platens having identical curvature
of the disc [14, 15], different types of spacers between platen
and disc [16, 17], and incurved Brazilian disc [18]. How-
ev\n\n\n### hits loading angle.{0,200\nloading angle 2α changes with the
change in the jaw curvature. The contact angle was measured
based on Eq. 4 developed by Markides and Kourkolis [22]
as follows;
α 

2K p
πwRD(1 −ρ)
(4)
123
 ===== PAGE 7/21 ===\n---\nloading angle in the ana-
lytical model. Further studies on the evolution of contact
123
 ===== PAGE 9/21 ===== Computational Particle Mechanics (2025) 12:1861–1881
1869
Fig. 9 Crack evolution in the Brazilian d\n---\nloading angle during loading regime are recommended for
future studies. The presented results clearly show that the
employed numerical model can be used to explore the stress
distribution and cracking evolution in\n\n\n### hits crack initiation.{0,\ncrack initiation and propagation. Micro-properties of the bonded particle
model were ﬁrst calibrated for a typical brittle material under different loading conditions. Loading platens with different
jaw curvatures (d\n---\ncrack initiation point from underneath of loading platens to the disc centre.
Keywords Tensile Strength · Brazilian Test · Jaw Curvature · Crack initiation · Bonded Particle Model
1 Introduction
The tensile strength \n---\ncrack initiation inside a Brazilian sample.
Some efforts have been made to eliminate the stress concen-
tration at the loading points and enforce the crack to initiate
at the disc centre. Such attempts include the us\n---\ncrack initiation, and fracture propa-
gation within the Brazilian test utilizing the bonded particle
model (BPM). Initially, the micro-properties of the BPM
were calibrated using experimental tests conducted on a bri\n---\ncrack initiation and propagation
inside the Brazilian disc
The process of crack initiation and propagation inside the
disc for different jaw curvature ratios is shown in Figs. 8,
9, 10, 11, 12 and 13. The generated c\n---\ncrack initiation stress were
measured for the jaw curvatures of 0.57, 0.67 and 0.8 and
the results are presented in Fig. 15. The results show that an
increase in micro-scale tensile strength leads to an increase in
t\n---\ncrack initiation stress.
No signiﬁcant change was observed in the failure mecha-
nism at different curvature ratios which are consistent with
the results presented in Figs. 11, 12, and 13.
4.1.2 FJ cohesion and FJ fr\n---\ncrack initiation
stress were measured for the jaw curvatures of 0.57, 0.67 and
0.8 and the results are presented in Fig. 16. Similarly, the FJ
friction angle was varied in the range of 28 to 47 degrees
and the result\n\n\n### hits platen.{0,200}\nplaten curvature and stress distribution within
the Brazilian disc and their impacts on the process of crack initiation and propagation. Micro-properties of the bonded particle
model were ﬁrst calibrated fo\n---\nplatens with different
jaw curvatures (disc-to-jaw curvature ratio in the range of 0 to 0.8) were simulated and the cracking mechanism inside the
Brazilian disc was investigated. Results show that for curva\n---\nplatens. When the curvature ratio approaches 0.8, tensile cracks initiate from the disc centre possibly due
to the longer contact length available. A sensitivity analysis on the effect of disc and loading p\n---\nplatens to the disc centre.
Keywords Tensile Strength · Brazilian Test · Jaw Curvature · Crack initiation · Bonded Particle Model
1 Introduction
The tensile strength of brittle materials is of great importa\n---\nplatens having identical curvature
of the disc [14, 15], different types of spacers between platen
and disc [16, 17], and incurved Brazilian disc [18]. How-
ever, further validation of these methods is stil\n---\nplatens to develop analytical models to calculate the stress
ﬁeld and its distribution in the Brazilian disc [20–25].
Some efforts have been carried out to understand the fail-
ure mechanism using experimen\n---\nplatens having the
curvature ratio (radius of loading platen to the disc radius)
of 1. They deduced that a 20° arc provides a good estimate
of the tensile strength. However, using the curvature ratio
of 1 s\n---\nplatens and the disc circumference. In a more recent study
by Serati et al. [26], over 450 experiments were conducted
on various types of brittle materials including hard rocks,
ceramics, Poly(methyl methac\n\n\n### hits curvature.{0,200}\ncurvature and stress distribution within
the Brazilian disc and their impacts on the process of crack initiation and propagation. Micro-properties of the bonded particle
model were ﬁrst calibrated for a typica\n---\ncurvatures (disc-to-jaw curvature ratio in the range of 0 to 0.8) were simulated and the cracking mechanism inside the
Brazilian disc was investigated. Results show that for curvature ratios less than 0.67, cr\n---\ncurvature ratio approaches 0.8, tensile cracks initiate from the disc centre possibly due
to the longer contact length available. A sensitivity analysis on the effect of disc and loading platen parameters was \n---\nCurvature · Crack initiation · Bonded Particle Model
1 Introduction
The tensile strength of brittle materials is of great importance
in several mining and civil engineering applications, such
as rock blasting \n---\ncurvature
of the disc [14, 15], different types of spacers between platen
and disc [16, 17], and incurved Brazilian disc [18]. How-
ever, further validation of these methods is still required when
applied to d\n---\ncurvature ratio (radius of loading platen to the disc radius)
of 1. They deduced that a 20° arc provides a good estimate
of the tensile strength. However, using the curvature ratio
of 1 stress concentration oc\n---\ncurvature, undesired friction mobilized at contact areas,
material brittleness, heterogeneity, and pre-existing defects
in the sample matrix. The above studies suggest that the key
challenge lies in conducting\n---\ncurvature on stress distribution and failure mechanism
are largely understudied. In addition, the identiﬁcation of ten-
sile and shear-generated cracks has been less explored. DEM
offer a systematic approach t\n\n\n### hits 2α.{0,120}\n2α ≥20° (α
is the half of contact angle at the disc centre)) to ensure
tensile crack initiates at the centre. However, the\n---\n2α changes with the
change in the jaw curvature. The contact angle was measured
based on Eq. 4 developed by Markides and K\n\n