
TEX=latexmk
TEXF=-pdf -pdflatex="pdflatex" -outdir="pdf"
BIB=biber

all: adaptive_timestep ampere_faraday bootstrap_current charge_states discretisation dreicer frozen-current heat-transport HyperresistivityFromPerturbation kinioniz_approx magnetic_compression matched_avalanche psi0psi1evaluation RunawayTransportRechesterRosenbluth SPIcoordinates SPIDeltaSource SvenssonTransport theory trappedbc

adaptive_timestep: adaptive_timestep.pdf

ampere_faraday: ampere_faraday.pdf

bootstrap_current: bootstrap_current.pdf

charge_states: charge_states.pdf

discretisation: discretisation.pdf

dreicer: dreicer.pdf

frozen-current: frozen-current.pdf

heat-transport: heat-transport.pdf

HyperresistivityFromPerturbation: HyperresistivityFromPerturbation.pdf

kinioniz_approx: kinioniz_approx.pdf

magnetic_compression: magnetic_compression.pdf

matched_avalanche: matched_avalanche.pdf

psi0psi1evaluation: psi0psi1evaluation.pdf

RunawayTransportRechesterRosenbluth: RunawayTransportRechesterRosenbluth.pdf

SPIcoordinates: SPIcoordinates.pdf

SPIDeltaSource: SPIDeltaSource.pdf

SvenssonTransport: SvenssonTransport.pdf

theory: theory.pdf

trappedbc: trappedbc.pdf

%.pdf: %.tex
	$(TEX) $(TEXF) -use-make $<

clean:
	rm -f *.fdb_latexmk *.fls
	rm -rf pdf/*
