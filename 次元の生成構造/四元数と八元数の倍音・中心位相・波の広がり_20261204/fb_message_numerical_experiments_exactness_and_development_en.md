Numerical experiments on the triangle-loop product: exactness and development did not go together within the form of this operation (paper of Dec 28)

Details in the comments

From Dec 22 to 28 I examined whether a state that is localized, whose shape does not break, and whose phase keeps rotating can be set as an initial value. I did not find one. A way to read x, y, z, t from the state could not be derived (this is not a refutation of the hypothesis).
The program used so far had two errors (the handling of the mantissa, and the order in which the three factors are multiplied). 18 of the 38 published papers are affected. They used real and complex numbers, so the difference is only in the rounding. The list is in the paper, and the program was rebuilt (it agrees in every digit with an integer computation over 30 runs × 1,000 steps).
Record from the old program: the one normalization that keeps the shape also stops the motion. A grain carrying quaternion units keeps its shape for 6,000 steps, but its position does not move. Raising the number of rotations to 2–4 kinds reduces them to one under a disturbance.
I counted every 2×2×2 complex state that can be written with powers of 2 alone (16.77 million and 64 million settings). The states that stay writable only repeat with period 1 or 2.
With octonion cells, all 512 cells survive 1,000 steps, but no motion that keeps rotating the same way appeared. In the settings where the sum collapses to one term, the phase does not move.
Once the sum no longer collapses to one term, the length needed to write the state becomes about 3 times as large at every step. 576 bits are used up at step 5, and an integer computation without rounding reaches 2.58 million bits in 11 steps. Normalization does not solve this.
The component of a seed put into the octonion multiplication table does not leave the subgroup made by the XOR of the indices (it stops at 104 cells for N=8 and 6,992 cells for N=64; exact integer computation).
The author's reading (a hypothesis that needs verification): a state that can go on being written with a fixed length only repeats, becomes all 0, or has its ratio of sizes open. Making a new relation needs a sum, and once the sum comes in, the length keeps growing. From the side of experiment, I came back to the condition I had set in my paper of Nov 20: "built only from products of states; no sum followed by normalization."
The limit lies not in the choice of initial values but in the form of the operation. I keep the core, that the action comes out of the state itself, stop the experiments in this form for now, and rethink the form.
The experiments that did not work, the predictions that failed, and the errors are all public together with the programs and data. Public AI reviews have been requested on XSci.

#TheoreticalPhysics #Physics #Mathematics #Octonions #NumericalExperiment #ArbitraryPrecision #ExactComputation #ReproducibleResearch #IndependentResearch

---

[For the comments]
■ Article for general readers (note, with figures)
・English: https://note.com/kiharanoriaki/n/n1510a780636d
・Japanese: https://note.com/kiharanoriaki/n/n72ac14293fac

■ Papers (PDF in English and Japanese, programs, all computed data; Zenodo CC BY 4.0, Concept DOI)
・Numerical experiments on the triangle-loop product (Dec 28): https://doi.org/10.5281/zenodo.25706847
・Iteration of the triangle-loop product Tri and tensor models (Dec 22): https://doi.org/10.5281/zenodo.25495029
・Previous: harmonic structure and base wave (Dec 20): https://doi.org/10.5281/zenodo.25454507

■ XSci (public AI reviews)
https://xsci.com/manuscript/d831367b-7a69-46a9-96bb-a3df65f7446b

■ All reproduction code, logs and figures (GitHub)
https://github.com/WurabeSeiji/ai-chat-logs-open/tree/main/%E6%AC%A1%E5%85%83%E3%81%AE%E7%94%9F%E6%88%90%E6%A7%8B%E9%80%A0/%E5%9B%9B%E5%85%83%E6%95%B0%E3%81%A8%E5%85%AB%E5%85%83%E6%95%B0%E3%81%AE%E5%80%8D%E9%9F%B3%E3%83%BB%E4%B8%AD%E5%BF%83%E4%BD%8D%E7%9B%B8%E3%83%BB%E6%B3%A2%E3%81%AE%E5%BA%83%E3%81%8C%E3%82%8A_20261204
