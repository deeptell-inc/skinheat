# Resubmission text for the APS form (previous manuscript LX20531)

Paste the two blocks below into the text box. Plain text, no title change requested.

---

RESPONSE TO THE REVIEWER COMMENTS

The previous version of this work (LX20531, submitted to Physical Review Letters as a Letter) was not sent for external review, so there are no reviewer comments to answer. The editors stated that they had not judged the validity of the manuscript and concluded that it was unlikely to meet the criteria of that journal for impact, innovation and interest. In response we have rewritten the work as a full-length regular article for Physical Review B. The derivations, the precision analysis of the numerics and the supporting data, which were in the Supplemental Material of the Letter, are now part of the main text, so that every statement can be checked without a separate file.

The exact rectification law and its proof are unchanged, and so are the conclusions on disorder. While preparing this version we re-examined every statement and every quoted number, and we extended the matrix-product-state calculations for the interacting chain. This led to changes of substance, which are listed first (items 1 to 7). The most important one is item 1: the previous version stated that a nearest-neighbour interaction does not renormalise the skin length; the extended calculations do not support that statement, and it is withdrawn. The title is unchanged.

LIST OF CHANGES (relative to LX20531)

Changes of substance

1. Interacting chain (Sec. V, Fig. 3, Tables I and II, abstract, introduction, conclusion). The previous version stated that an interaction up to V = 2J leaves the slope of the logarithmic ratio unchanged within about 4% and acts as a length-independent prefactor. That statement rested on two chain lengths at bond dimension 256 and on a three-length series at bond dimension 128, which the new calibration shows does not resolve the reverse response well enough. We have run a new series at kappa = 0.05J for L = 12, 16 and 20, V = 0 and V = 2J, bond dimensions 128, 192 and 256, all propagated to t = 100/J without a stopping criterion, with a time-step check and a free-fermion calibration for every length and bond dimension. The result is different. At kappa = 0.05J and V = 2J the forward response is lower by 28-36%, by an amount that grows with L, and the reverse response is unchanged within the numerical precision. Between L = 12 and 20 the logarithmic ratio therefore grows with a slope 14-21% below the free value. The data do not decide whether this is a renormalised skin length or a prefactor that saturates in longer chains, and the article says so. Section V, Fig. 3 and Tables I and II are rewritten from the new series. The earlier runs of lower precision (kappa = 0.03J, 0.1J and 0.2J, and the run with an infinite-temperature bath) are no longer used in the article; they remain in the data archive.

2. Experimental realisation (Sec. VIII, Table IV). The coupling to the auxiliary modes was printed with the phase on the wrong operator, which gives a diode of the opposite direction; it now reads g[a_j^dagger (c_j + e^{i phi} c_{j+1}) + h.c.]. The elimination of the auxiliary modes yields an energy-independent loss only if their linewidth exceeds the bandwidth, Gamma_a >> 4J. This condition is now stated and tested on a chain with explicit auxiliary modes (99%, 96%, 75% and 17% of the exponent of the law for Gamma_a = 20J, 10J, 4J and J). The circuit parameters are changed accordingly (Gamma_a = 2 pi x 200 MHz, g = 2 pi x 5-10 MHz). The cold-atom proposal is reduced to the statement that its two ingredients have been demonstrated separately, and Table IV now lists the circuit only.

3. Relation to earlier work (abstract, introduction, Sec. III A). For the uniform chain the ratio of the two transmissions follows from the closed-form gains of directional amplifiers and from the similarity transformation of the Hatano-Nelson chain. This is now stated, the introduction describes what the amplifier literature has and has not analysed, and six references are added. The article places its contribution on the heat-current response between thermal reservoirs, its thermodynamic cost, and its behaviour beyond nearest neighbours, with disorder and with interactions.

4. Entropy production (Sec. VI C, Fig. 4(a), abstract, conclusion). The previous version described the entropy produced per rectified heat as growing in proportion to 1/xi. The exact relation is sigma_f/dQ_f = (1/T_c - 1/T_h)(1 + Q_B/dQ_f), where Q_B is the heat absorbed by the bulk bath: the lossless value is the limit of vanishing loss, and the excess Q_B/dQ_f is (30-34) kappa/J at L = 40. The relation is now Eq. (16), and Fig. 4(a) compares the data with its right-hand side.

5. Non-Bloch exponent (Sec. IV). The roles of the two roots were interchanged in the text before Eq. (13); the transmission from left to right grows as |beta_2|^L and the reverse one as |beta_3|^{-L}. Equation (13) is unchanged. The statement that the leading term reproduces a sign change of the asymmetry is removed: the sign change occurs outside the band, where both transmissions are below 1e-27, and is a finite-size effect. The size of the remainder is now quantified, the thermal average is no longer described as an average of the inverse localisation length, and the statements on the winding number specify the reference energies for which they hold.

6. Bosonic carriers (Sec. III B, abstract). The identity for the ratio does not depend on the statistics, but the bosonic heat current requires the whole band to lie above the chemical potential. This restriction is now stated, the article says that no bosonic currents were computed and that the results with gain and with a thermal bath are for fermions, and the abstract no longer claims validity for bosonic carriers.

7. Definitions and quantitative statements.
(a) Sec. II B: xi is defined as the localisation length of the density of the skin modes (the amplitude decays with 2 xi), and the sign convention of the energy and particle currents is the same in all equations.
(b) Sec. II C: the two lead implementations are compared with measured values. With K = 10 modes the throughput is 27-38% below the wide-band value, with K = 80 it is within 7%, and with K = 160 it is 2-9% above. The ratio is the same in all cases.
(c) Sec. II D: the rectification coefficient defined from the total currents is given for one parameter set (kappa = 0.3J, K = 40) with its values for L = 10 to 80.
(d) Sec. VI A, VI B: the entropy production vanishes when all reservoirs share one temperature and one chemical potential. The two responses are independent of the bath state; the numerical bounds are now given for the stated ranges of bath temperature and chemical potential. A discretised bath whose damping equals its level spacing leaves a ripple of about 9% in the effective loss rate, so the values for the five discretisations approach the Lindblad value only on average; this is stated.
(e) Sec. VI D: the breaking of the mirror identity by on-site disorder is quoted as a range over twelve samples (9e-5 J to 3e-3 J) instead of one sample.
(f) Sec. VII: the additivity of the decay rates is quoted with its measured accuracy (within 2% at disorder width 0.5J, 11% at J, an excess of 37-40% at 2J); the number of samples is stated for the sum rule (900) and for Fig. 4(c) (100).

Format

8. The Letter and its Supplemental Material are merged into one regular article with nine numbered sections, four figures, four tables and 53 references (12 pages). There is no Supplemental Material. The abstract is rewritten for the regular-article format.

9. Introduction. A paragraph on related work was added (diffusive skin effect in thermal metamaterials, nonreciprocal routing of thermal noise in cascaded networks, directional amplification, transport theory of non-Hermitian nonreciprocal systems, boundary-driven open quantum systems). A paragraph outlining the sections and stating the units and default parameters was added.

10. Sections II to VII. The Lyapunov equation for the Gaussian steady state, the two implementations of the leads, the full proof of the tridiagonal identity with its consequences, the treatment of same-chirality gain, the derivation of the non-Bloch form of the exponent, the superfermion matrix-product-state method, the construction of the finite-temperature bath, the proof of the mirror identity for the entropy production and the disorder data with the table of decay rates were moved from the Supplemental Material into the main text.

11. A remark in the Supplemental Material about an alternative linear-response evaluation that was not used for any reported result has been removed.

12. Wording. Long sentences were split and several formulations were made more direct. Figure captions no longer use bold lead sentences.

13. Cover letter. The list of suggested referees was revised for the readership of Physical Review B.

14. An "AI use disclosure" section was added before the Data availability statement, in accordance with the APS policy on AI tools.

Numerical corrections

15. A script that recomputes every number quoted in the text from the archived data and requires the result to be printed in the manuscript (part of the public repository) found the following errors in the previous version, in addition to the items above. None of them affects the exact law.
(a) Sec. III and the caption of Fig. 1: at kappa = 0.07J the forward throughput is 45% of its lossless value, not 49%.
(b) Sec. III and Fig. 1(b): the agreement with the exact law was described as holding "to all digits" for all points. It holds to 2e-11 in the logarithm up to a ratio of e^48 and to 2e-6 at e^72; one parameter set beyond this (kappa = 0.3J, L = 160), whose reverse response is below double precision, is omitted from the figure, and this is stated in the text.
(c) Sec. V: the exact check of the vectorised Lindbladian holds to better than 1e-10 (previously quoted as 1e-15).
(d) Sec. VI: the caption of Fig. 4 says that a particle sink costs about 500 times more entropy (previously "three orders of magnitude").
(e) Sec. VII: the sum rule for bond disorder is verified to 3e-14 (previously 1e-14); the median throughput at disorder width 4J is 1.6e-7 (previously misprinted as 1.6e-6); a throughput above 1e-3 requires a disorder width below 1.5J (previously 2J).
(f) The condition for a rectification above 0.99 is quoted as (L-1)/xi > 2.65 throughout (previously rounded to 2.6 in one place), and the chain length it requires at kappa/J = 0.05 is 54 (previously rounded to 60).
(g) Conclusion: the previous version stated that next-nearest-neighbour hopping lowers the throughput and never changes the slope. Next-nearest-neighbour hopping changes the exponent, as the results section already showed; the Conclusion now says that it replaces the constant exponent by its energy-resolved non-Bloch form. The comparison with nonlinear thermal rectifiers no longer quotes a factor.

16. Figures. Fig. 3 is new (item 1). Fig. 4(a) shows the right-hand side of the entropy relation and the lossless value (item 4). The axis range of Fig. 4(c) was extended so that all data are visible, and Fig. 1(b) omits the one point described in item 15(b).
