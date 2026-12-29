### Abstract @1375\nAbstract: The Brazilian Test is the most used test to determine the indirect tensile strength for brittle
materials like concrete. It has been observed that the success of the test depends on the cracks
initiation point position and therefore the arch loading angle; a crack appears in the center of the disk
when the test is valid. To this effect, using Fast Lagrangian of Continua code FLAC2D; numerical
analyses were performed to study the impact of the arch loading angle on the initial crack’s position
in a 70 mm diameter Brazilian disk of concrete and mortar under loading arch 2α which varies from
5–45◦. The distribution of stresses and the tensile strength at the center of the Brazilian disk obtained
numerically was closely similar to analytical and experimental existing solutions. The results showed
that to obtain a meaningful and validated test with the most accurate indirect tensile strength, it is
recommended to take a loading arch 2α ≥20◦for the concrete and 2α ≥10◦for the mortar.
Keywords: indirect tensile strength; Brazilian test; concrete; mortar; crack initiation points; stress dis-
tribution
1. Introduction
As two typical concrete-like materials; concrete and mortar are the most used brittle
materials in civil engineering structures [1]. The brittle materials are characterized by a
strong compression, but they are much weaker in tension. Conceptually, to describe the
mechanical failure of brittle materials, it is appropriate to evaluate the tensile strength
rather than to evaluate the compressive strength [2,3]. Nevertheless, the determination of
direct tensile strength is so difﬁcult to perform [4]. Therefore, indirect tensile tests have
been developed, including the diametrical compression on a disk to calculate the tensile
strength of brittle materials [2].
The so-called ”Brazilian Test” is the most used test to determine the indirect tensile
strength for brittle materials like concrete [2,5]. It is a simple indirect testing method for
determining the tensile strength. For reasons of economy and simplicity, this test has been
widely used to measure the tensile strength of concrete [3]. The indirect tensile strength is
calculated assuming that failure initiates at the point of maximum tensile stress, i.e., at the
center of the disk [5–8].
Several experimental and numerical studies in the mechanic of rocks have been
interested by the observation of crack initiation point positions in the Brazilian disk [6–15],
underlined out that to obtain a valid tensile test; the failure must initiate at the center of
the disk. However, under certain conditions, a failure can be initiated at the loading points
along with the compressed diameter of the disk resulting from an invalid test that gives
a maximum tensile stress away from the center of the disk. Yu et al. [16] demonstrated
that if the contact angle exceeds 20◦, the crack initiates in the center of the disk and the
dispersion of the ﬁnal tensile strength is small. It has been observed by Erarslan et al. [6]
that the central failure of the disk is guaranteed for the used loading archs 20◦≤2α ≤30◦.
Appl. Sci. 2021, 11, 3573. https://doi.org/10.3390/app11083573
https://www.mdpi.com/journal/applsci
\n===== PAGE 2/21 =====\nAppl. Sci. 2021, 11, 3573
2 of 21
Accordingly, the position of the crack’s initiation point is highly related to the contact
arch loading angle between the jaws and the disk specimen, so the contact angle plays a
signiﬁcant role in the validity of the test [6,17]. \n\n\n### Introduction @2499\nIntroduction
As two typical concrete-like materials; concrete and mortar are the most used brittle
materials in civil engineering structures [1]. The brittle materials are characterized by a
strong compression, but they are much weaker in tension. Conceptually, to describe the
mechanical failure of brittle materials, it is appropriate to evaluate the tensile strength
rather than to evaluate the compressive strength [2,3]. Nevertheless, the determination of
direct tensile strength is so difﬁcult to perform [4]. Therefore, indirect tensile tests have
been developed, including the diametrical compression on a disk to calculate the tensile
strength of brittle materials [2].
The so-called ”Brazilian Test” is the most used test to determine the indirect tensile
strength for brittle materials like concrete [2,5]. It is a simple indirect testing method for
determining the tensile strength. For reasons of economy and simplicity, this test has been
widely used to measure the tensile strength of concrete [3]. The indirect tensile strength is
calculated assuming that failure initiates at the point of maximum tensile stress, i.e., at the
center of the disk [5–8].
Several experimental and numerical studies in the mechanic of rocks have been
interested by the observation of crack initiation point positions in the Brazilian disk [6–15],
underlined out that to obtain a valid tensile test; the failure must initiate at the center of
the disk. However, under certain conditions, a failure can be initiated at the loading points
along with the compressed diameter of the disk resulting from an invalid test that gives
a maximum tensile stress away from the center of the disk. Yu et al. [16] demonstrated
that if the contact angle exceeds 20◦, the crack initiates in the center of the disk and the
dispersion of the ﬁnal tensile strength is small. It has been observed by Erarslan et al. [6]
that the central failure of the disk is guaranteed for the used loading archs 20◦≤2α ≤30◦.
Appl. Sci. 2021, 11, 3573. https://doi.org/10.3390/app11083573
https://www.mdpi.com/journal/applsci
\n===== PAGE 2/21 =====\nAppl. Sci. 2021, 11, 3573
2 of 21
Accordingly, the position of the crack’s initiation point is highly related to the contact
arch loading angle between the jaws and the disk specimen, so the contact angle plays a
signiﬁcant role in the validity of the test [6,17]. An experimental study was conducted by Jin
et al. [8] to investigate the inﬂuence of the specimen size on the tensile strength for concrete
and mortar disks in Brazilian tests with a loading arch of 20◦. It has been concluded by
Carmona [18] that the values of indirect tensile strength is independent from the size of
the specimen. In their studies, Jin et al. [8] did not give any recommendation regarding
the optimum values of the arch loading angles leading to a successful test. Therefore, the
crack’s initiation position of concrete-like materials is one of the main problems of the
Brazilian test. The application of numerical simulation methods such as Finite Element
Method or Discretize Element Method has been extended to study the crack initiation and
propagation by several researches [5,6,19,20]; it has been concluded that such tools are
suitable to analyze the crack initiation process.
By conducting the test in the laboratory, the main question is: What are the optimal
loading arch under which the Brazilian Test can become meaningful and guaranteed?
To this effect, this numerical analysis using FLAC2D [\n\n\n### Conclusion @23092\nConclusions
This paper aims at the numerical analysis of the inﬂuence of arch loading angle (which
varies from 5–45◦) on the success of the Brazilian Test for the concrete and mortar specimens
tested by Jin et al. [8]. The position of initial cracks of the Brazilian disk has been thoroughly
investigated since different numerical results have been acquired.
The main ﬁndings from the numerical analysis conducted by the FLAC2D code are
the following:
•
It has been conﬁrmed that the Splitting Tension Test (or Brazilian test) makes it possible
to impose a practically homogeneous tensile stress ﬁeld in the central zone of the disk
in 0.8H and a compression in 0.1H on both sides.
•
The numerical ratio σG
c /σG
t between the tensile and compressive stress at the specimen
center for all simulated concretes and mortars respects the Grifﬁth failure criterion if
the test is successful.
•
The initiation of cracks starts from the center of the disks of concrete if the loading
angle is between 20–45◦, thus allowing the validity of the test. Nevertheless, the tensile
strength values for 2α, which varies from 5–15◦, were insigniﬁcant (unsuccessful test).
•
For the mortar disks, the crack initiation starts from the loading points (tension failure)
but spreads rapidly towards the center, thus giving signiﬁcant tensile strength value
in the case of 2α = 10◦loading angle. The validity of the test is guaranteed if the angle
10◦≤2α ≤45◦.
•
It is conﬁrmed that the possibility of compressive failure near the specimen’s loaded
points is reduced considerably if the loading angle is increased. Consequently, the
possibility of a central crack initiating will increase, thus giving a validated and a
successful test [31].
Author Contributions: Conceptualization, M.F.B.; methodology, M.F.B and M.B.; software, M.F.B.;
validation, M.F.B.; formal analysis, M.F.B.; investigation, M.F.B. and M.B.; resources, M.F.B.; data
curation, M.F.B.; writing-original draft, M.F.B.; preparation, M.F.B.; writing-review and editing,
M.F.B. and M.B.; visualization, M.F.B.; supervision, M.F.B.; project administration, M.F.B.; funding
acquisition, M.F.B. All authors have read and agreed to the published version of the manuscript.
\n===== PAGE 20/21 =====\nAppl. Sci. 2021, 11, 3573
20 of 21
Funding: This research received no external funding.
Institutional Review Board Statement: Not applicable.
Informed Consent Statement: Informed consent was obtained from all subjects involved in the study.
Data Availability Statement: the study did not report any data.
Acknowledgments: Special thanks from the ﬁrst author goes to Hima Abdelkader from the Uni-
versity of Hamma Lakhdar El Oued Algeria for his help and continuous encouragement. Thanks
extended to the General Directory of Scientiﬁc Research and Technological Development (DGRSDT);
Ministry of Higher Education and Scientiﬁc Research/Algeria for support publishing this work.
Conﬂicts of Interest: The authors declare no conﬂict of interest.
References
1.
Lambert, D.E.; Ross, C.A. Strain rate effects on dynamic fracture and strength. Int. J. Impact Eng. 2000, 24, 985–998. [CrossRef]
2.
Wei, X.X.; Chau, K.T. Three dimensional analytical solution for ﬁnite circular cylinders subjected to indirect tensile test. Int. J.
Solids Struct. 2013, 50, 2395–2406. [CrossRef]
3.
Carmona, S.; Aguado, A. New model for the indirect determination of the tensile stress–strain curve of concrete by means of the
Brazilian test. Mater. Struct. 2012, 45, 1473–1485. [CrossR\n\n\n### Conclusions @23092\nConclusions
This paper aims at the numerical analysis of the inﬂuence of arch loading angle (which
varies from 5–45◦) on the success of the Brazilian Test for the concrete and mortar specimens
tested by Jin et al. [8]. The position of initial cracks of the Brazilian disk has been thoroughly
investigated since different numerical results have been acquired.
The main ﬁndings from the numerical analysis conducted by the FLAC2D code are
the following:
•
It has been conﬁrmed that the Splitting Tension Test (or Brazilian test) makes it possible
to impose a practically homogeneous tensile stress ﬁeld in the central zone of the disk
in 0.8H and a compression in 0.1H on both sides.
•
The numerical ratio σG
c /σG
t between the tensile and compressive stress at the specimen
center for all simulated concretes and mortars respects the Grifﬁth failure criterion if
the test is successful.
•
The initiation of cracks starts from the center of the disks of concrete if the loading
angle is between 20–45◦, thus allowing the validity of the test. Nevertheless, the tensile
strength values for 2α, which varies from 5–15◦, were insigniﬁcant (unsuccessful test).
•
For the mortar disks, the crack initiation starts from the loading points (tension failure)
but spreads rapidly towards the center, thus giving signiﬁcant tensile strength value
in the case of 2α = 10◦loading angle. The validity of the test is guaranteed if the angle
10◦≤2α ≤45◦.
•
It is conﬁrmed that the possibility of compressive failure near the specimen’s loaded
points is reduced considerably if the loading angle is increased. Consequently, the
possibility of a central crack initiating will increase, thus giving a validated and a
successful test [31].
Author Contributions: Conceptualization, M.F.B.; methodology, M.F.B and M.B.; software, M.F.B.;
validation, M.F.B.; formal analysis, M.F.B.; investigation, M.F.B. and M.B.; resources, M.F.B.; data
curation, M.F.B.; writing-original draft, M.F.B.; preparation, M.F.B.; writing-review and editing,
M.F.B. and M.B.; visualization, M.F.B.; supervision, M.F.B.; project administration, M.F.B.; funding
acquisition, M.F.B. All authors have read and agreed to the published version of the manuscript.
\n===== PAGE 20/21 =====\nAppl. Sci. 2021, 11, 3573
20 of 21
Funding: This research received no external funding.
Institutional Review Board Statement: Not applicable.
Informed Consent Statement: Informed consent was obtained from all subjects involved in the study.
Data Availability Statement: the study did not report any data.
Acknowledgments: Special thanks from the ﬁrst author goes to Hima Abdelkader from the Uni-
versity of Hamma Lakhdar El Oued Algeria for his help and continuous encouragement. Thanks
extended to the General Directory of Scientiﬁc Research and Technological Development (DGRSDT);
Ministry of Higher Education and Scientiﬁc Research/Algeria for support publishing this work.
Conﬂicts of Interest: The authors declare no conﬂict of interest.
References
1.
Lambert, D.E.; Ross, C.A. Strain rate effects on dynamic fracture and strength. Int. J. Impact Eng. 2000, 24, 985–998. [CrossRef]
2.
Wei, X.X.; Chau, K.T. Three dimensional analytical solution for ﬁnite circular cylinders subjected to indirect tensile test. Int. J.
Solids Struct. 2013, 50, 2395–2406. [CrossRef]
3.
Carmona, S.; Aguado, A. New model for the indirect determination of the tensile stress–strain curve of concrete by means of the
Brazilian test. Mater. Struct. 2012, 45, 1473–1485. [CrossR\n\n\n### Results @19459\nResults and Discussion
As indicated previously, according to the Grifﬁth criterion, the value of maximum
and minimum principal stresses (at the center) are respectively obtained using Equa-
tions (3) and (4). The numerical ratio σG
c /σG
t between the tensile and compressive stress at
the specimen center was presented for all simulated concretes and mortars in Tables 3 and 5,
respectively. It should be pointed out that the ratio σG
c /σG
t calculated numerically for con-
cretes and mortars respects the Grifﬁth failure criterion conﬁrming for another time the
validity of our numerical model.
The initial crack location observed numerically was presented for each case studied in
Tables 4 and 5. For some samples, the fractures are not at the center [23]. This last remark
was indeed approved by the results obtained for the different concretes and mortars.
Figures 6 and 7 respectively give the crack initiation positions for all simulated con-
cretes and mortars under different arch loading angles studied as indicated in Tables 4 and 5,
respectively.
Figure 6. Cont.
\n===== PAGE 13/21 =====\nAppl. Sci. 2021, 11, 3573
13 of 21
Figure 6. Distribution of maximum shear strains. Crack initiation point positions in the disk of concretes tested by [8].
\n===== PAGE 18/21 =====\nAppl. Sci. 2021, 11, 3573
18 of 21
Figure 7. Distribution of maximum shear strains. Crack initiation point positions in the disk of mortar tested by [8].
In the case of concrete, it is clear that the initiation of cracks starts from the center
of the disks if the loading angle is between 20–45◦, thus allowing the validity of the test
(Figure 6). From Figure 6, angles that equal to 5◦and 10◦, the shear failure is recorded at
the loaded points. For 2α = 15◦, a tension failure near the loaded points is recorded. So, we
can say that the tensile strength values for 2α, which varies from 5–15◦, were insigniﬁcant
(unsuccessful test).
Figure 7 shows the initiation of crack point positions in the case of mortar disks under
a various arch loading angle. In contrast with concrete, it was observed that the initiation
of cracks starts in the center of the mortar disks if the loading angle 2α is higher than 10◦.
In the case of 2α = 10◦, the crack initiation starts from the loading points (tension fail-
ure), but spreads rapidly towards the center, thus giving signiﬁcant tensile strength value.
The distribution of horizontal and vertical stress along the loaded vertical diameter
for the concrete disks tested by Jin et al. [8] in two cases of arch loading angles 15◦and
40◦, respectively, is shown in Figure 8. Numerical and analytical predictions are in good
agreement with a maximum relative difference of 8.54%.
A maximum horizontal tensile stress σx along the loaded vertical diameter is localized
at the center of the disk, which decreases when moving away from the center, becoming
horizontal compressive stress at the loaded disk ends [30].
It is noted that the compressive stresses and the stress concentration degree near
the loaded points of the disk can be dramatically decreased with increasing the loading
angle. Therefore, we can say that the possibility of compressive failure near the specimens
loaded points is reduced considerably if the loading angle is increased. Consequently, the
possibility of a central crack initiating will increase, thus giving a validated and a successful
response [31].
\n===== PAGE 19/21 =====\nAppl. Sci. 2021, 11, 3573
19 of 21
Figure 8. Distribution of horizonta\n\n\n### hits loading angle.{0,200\nLoading Angle on Initial
Cracks Position Point: Application to the Brazilian Test
Meriem Fakhreddine Bouali 1,*
and Mounir Bouassida 2


Citation: Bouali, M.F.; Bouassida, M.
Numerical Simulation o\n---\nLoading Angle on Initial Cracks
Position Point: Application to the
Brazilian Test. Appl. Sci. 2021, 11,
3573. https://doi.org/10.3390/
app11083573
Academic Editor: Stefano Dal Pont
Received: 14 March 2021
Accepted\n---\nloading angle; a crack appears in the center of the disk
when the test is valid. To this effect, using Fast Lagrangian of Continua code FLAC2D; numerical
analyses were performed to study the impact of the arch loa\n---\nloading angle between the jaws and the disk specimen, so the contact angle plays a
signiﬁcant role in the validity of the test [6,17]. An experimental study was conducted by Jin
et al. [8] to investigate the inﬂue\n---\nloading angles leading to a successful test. Therefore, the
crack’s initiation position of concrete-like materials is one of the main problems of the
Brazilian test. The application of numerical simulation methods\n---\nloading angle and initial cracks position point on the success of the
disks of concrete and mortar tested by Jin et al. [8] under loading arch 2α which varies
from 5–45◦. The ratio between the tensile and compress\n---\nloading angle 2α = 15◦, obtained numerically and analytically [25] (Equations (1) and (2)),
are shown in Figure 2 for comparison purposes.
Figure 2. Distribution of vertical and horizontal stresses through the loa\n---\nloading angle 2α equal to 15◦.
Figure 4. Evolution of the horizontal stress in the center of the disk tested by [6] versus the number
of iterations.
After a few steps of the elastic phase, the plastic phase is ini\n\n\n### hits crack initiation.{0,\ncrack initiation points; stress dis-
tribution
1. Introduction
As two typical concrete-like materials; concrete and mortar are the most used brittle
materials in civil engineering structures [1]. The brittle material\n---\ncrack initiation point positions in the Brazilian disk [6–15],
underlined out that to obtain a valid tensile test; the failure must initiate at the center of
the disk. However, under certain conditions, a failure can\n---\ncrack initiation and
propagation by several researches [5,6,19,20]; it has been concluded that such tools are
suitable to analyze the crack initiation process.
By conducting the test in the laboratory, the main quest\n---\ncrack initiation point position of concrete and mortar were studied
under Brazilian test conditions.
2. Brazilian Test Analytical Solution
The Brazilian test is a standardized laboratory method measuring the tensile \n---\ncrack initiation occurs. The simulations were carried out considering the
strain-softening material model. To control the variation in friction, cohesion, and dilation
as a function of plastic shear strain, and tensi\n---\ncrack initiation). The failure is brutal and qualiﬁed a brittle failure. As indicated by
Erarslan et al. [6], a crack initiation from the center of the disk for the different cases of arch
loading angles 15◦, 20◦, an\n---\ncrack initiation point positions, and applied pressure in the disk tested by [6].
The effect of the specimen size on the tensile strength has been studied by Jin et al. [8]
for concrete and mortar disks with a diamet\n---\ncrack initiation
occurred at the center of the disk in all loading arch simulations (Figure 5). Moreover, the
 ===== PAGE 8/21 ===== Appl. Sci. 2021, 11, 3573
8 of 21
good agreement of the numerical results in comp\n\n\n### hits 2α.{0,120}\n2α which varies from
5–45◦. The distribution of stresses and the tensile strength at the center of the Brazilian disk obta\n---\n2α ≥20◦for the concrete and 2α ≥10◦for the mortar.
Keywords: indirect tensile strength; Brazilian test; concrete; mortar; \n---\n2α ≤30◦.
Appl. Sci. 2021, 11, 3573. https://doi.org/10.3390/app11083573
https://www.mdpi.com/journal/applsci
 ===== PAGE \n---\n2α which varies
from 5–45◦. The ratio between the tensile and compressive stress at the specimen center
(σG
c /σG
t ) was \n---\n2α
i
1 −2
  r
R
2 cos 2α +
  r
R
4 −tan−1
"
1 +
  r
R
2
1 −
  r
R
2 tan α
#


(1)
σr = −
P
πRtα



h
1 −
  r
R
\n---\n2α
i
1 −2
  r
R
2 cos 2α +
  r
R
4 + tan−1
"
1 +
  r
R
2
1 −
  r
R
2 tan α
#


(2)
where:
R: The radius of the disk\n---\n2α: The angular distance over which P is assumed.
According to the Grifﬁth criterion, experimental and numerical studies c\n---\n2α
α
−1

≈+ P
πRt
(3)
 ===== PAGE 3/21 ===== Appl. Sci. 2021, 11, 3573
3 of 21
σC
r = −
P
πRtα
sin 2α
α
+ 1

≈−3P
πRt\n\n