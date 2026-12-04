import csv
import numpy as np
with open("1n24MeVpops.csv", "r") as file:
    data = csv.reader(file)
    energy = np.zeros(0)
    crossSection = np.zeros(0)
    i=0
    for row in data:
        i+=1
        ## energy.append(str(str(i)) + ":")
        energy = np.append(energy, float(row[1]))
        ##crossSection.append(str(i) + ":")
        crossSection = np.append(crossSection, float(row[2]))
    crossSection = crossSection/sum(crossSection)
    excitationEnergies = np.random.choice(energy, size=1000000, p=crossSection)

########### for 2n

with open("2n24MeVpops.csv", "r") as file:
    data = csv.reader(file)
    energy = np.zeros(0)
    TncrossSection = np.zeros(0)
    i=0
    for row in data:
        i+=1
        ## energy.append(str(str(i)) + ":")
        energy = np.append(energy, float(row[1]))
        ##crossSection.append(str(i) + ":")
        TncrossSection = np.append(TncrossSection, float(row[2]))
    TncrossSection = TncrossSection/sum(TncrossSection)
    TnexcitationEnergies = np.random.choice(energy, size=1000000, p=TncrossSection)


with open("EnergyDistribution24MeV.csv", "w") as f:
    writer = csv.writer(f)
    for i in range(len(excitationEnergies)):
        writer.writerow([excitationEnergies[i]])
    for i in range(len(TnexcitationEnergies)):
        writer.writerow([TnexcitationEnergies[i]]) ##Writing them in the same csv to make dealing with it in c++ easier !