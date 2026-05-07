# PotList Reference

## NOE
```python
from noePotTools import create_NOEPot
pot = create_NOEPot("name", "file.tbl")
pot.setScale(30)
pot.setPotType("soft")      # soft, hard, or hybrid
pot.setThreshold(0)
```

## RDC
```python
from rdcPotTools import create_RDCPot, scale_toNH
rdc = create_RDCPot("label", "file.tbl", tensor)
scale_toNH(rdc)             # normalize to NH scale
rdc.setScale(0.1)
rdc.setShowAllRestraints(1)
```
- Ensemble: DO NOT wrap in AvePot (RDC has built-in ensemble averaging)
- `aveType` controls ambiguous assignments, NOT ensemble averaging

## Dihedral
```python
from dihedralPotTools import create_DihedralPot
protocol.initDihedrals("talos.tbl")
potList.append(XplorPot("CDIH"))
potList["CDIH"].setThreshold(2)
```

## HBDA / HBDB
```python
protocol.initHBDA("hbda.tbl")
potList.append(XplorPot("HBDA"))
protocol.initHBDB()
potList.append(XplorPot("HBDB"))
```

## TorsionDB
```python
from torsionDBPotTools import create_TorsionDBPot
torsionDB = create_TorsionDBPot("tDB")
```

## Radius of Gyration
```python
from gyrPotTools import create_GyrPot
gyr = create_GyrPot("name", "segi A and resi 6:51")
```

## Repel
```python
from repelPotTools import create_RepelPot, initRepel
repel = create_RepelPot("repel")
initRepel(repel, use14=False)

# High-temp: CA-only repulsion
initRepel(repel, use14=True, scale=0.004, repel=1.2, moveTol=45,
          interactingAtoms='name CA')
```

## Terminal 1-4 Repulsion
```python
repel14 = torsionDBPotTools.create_Terminal14Pot("repel14")
```

## Alignment Tensor
```python
from varTensorTools import create_VarTensor, calcTensorOrientation, calcTensor
tensor = create_VarTensor("name")
tensor.setDa(14)
tensor.setRh(0.2)
tensor.setFreedom("varyDa, varyRh")  # or "fixDa, fixRh" or "fix"

# Ensemble mode:
tensor.setEnsembleDa(1)
tensor.setEnsembleRh(1)
tensor.setSpreadDa(1e-5 * abs(Da))
tensor.setScaleDa(1e5)
```

## RAPPot (ensemble alignment)
```python
from posRMSDPotTools import RAPPot
rap = RAPPot("rap", "name CA or name C or name N", tol=0.5)
```

## Ensemble Average Wrapper
```python
from avePot import AvePot
pot = AvePot(create_NOEPot(name, file))  # wraps for ensemble averaging
```

## Simulation Tools
```python
from simulationTools import (
    MultRamp, StaticRamp, InitialParams, FinalParams,
    AnnealIVM, StructureLoop,
)

# MultRamp: linear ramp from start to end
rampedParams.append(MultRamp(2, 30, "noe.setScale( VALUE )"))

# StaticRamp: set once at a specific phase
highTempParams.append(StaticRamp("potList['CDIH'].setScale(10)"))

# AnnealIVM: temperature cooling with parameter ramping
cool = AnnealIVM(initTemp=3000, finalTemp=25, tempStep=12.5,
                 ivm=dyn, rampedParams=rampedParams)

# StructureLoop: iterate over many structures
StructureLoop(
    numStructures=100,
    pdbTemplate="out/test_STRUCTURE.pdb",
    structLoopAction=structLoopAction,
    genViolationStats=1,
    averagePotList=potList,
    averageTopFraction=0.2,
    averageFilename="out/SCRIPT_ave.pdb",
).run()
```
