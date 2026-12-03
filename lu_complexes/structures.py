"""Parent structures transcribed from Lu.pdf names and condensed structures."""
arm='CC(=O)O'
end=f'N({arm}){arm}'
def arms(bridge):
    return 'O=C(O)CN(CC(=O)O)'+bridge+end
def dtpa(left,center,right):
    return f'N({left[0]})({left[1]})CCN({center})CCN({right[0]}){right[1]}'
def macro(arms):
    return 'N1('+arms[0]+')' + ''.join('CCN('+arm+')' for arm in arms[1:])+'CC1'
amide='CC(=O)NC'
acidpair=(arm,arm)
structures={
 '164':'CC(=O)C=C(O)C','3022':'O=C(O)C(O)C(O)C(O)C(=O)O','3612':'CCC(C)(O)C(=O)O',
 '482':'CCC(CC)(C(=O)O)C(=O)O','485':'CCCC(CCC)(C(=O)O)C(=O)O','1589':'Nc1ccccc1C(=O)O',
 '2926':'CCC(C(=O)O)NC(C(=O)O)C(=O)O','2436':'O=C(O)CN(CP(=O)(O)O)CCN(CP(=O)(O)O)CC(=O)O',
 '2924':'O=C(O)C(NCC(C(=O)O)NC(C(=O)O)C(=O)O)C(=O)O','3881':'O=C(O)CN1C(C(=O)O)CCCC1C(=O)O',
 '2394':'O=C(O)COc1ccccc1OCC(=O)O','4753':'CCN(CC(=O)O)CCN(CC)CC(=O)O',
 '2573':'O=C(O)CC(C(=O)O)NCCCNC(CC(=O)O)C(=O)O','2562':'O=C(O)CC(C(=O)O)NCC(O)CNC(CC(=O)O)C(=O)O',
 '1101':'O=C(O)CCCC(C(=O)O)NCCNC(CCCC(=O)O)C(=O)O',
 '3389':'O=C(O)CN(C(C)C(=O)O)CCN(CC(=O)O)C(C)C(=O)O','3388':'O=C(O)CN(CCC(=O)O)CCN(CC(=O)O)CCC(=O)O',
 '5004':arms('CC(CCC)'),'7164':arms('C(C)CC(C)'),'5003':arms('CC(C(C)CC)'),'1901':arms('c1ccccc1'),
 '7165':arms('CC(CCCC)'),'5076':arms('CC(CC(C)C)'),'5138':arms('CC(CCCCCC)'),'1919':arms('C(c1ccccc1)C'),
 '2936':'O=C(O)CCN(CCC(=O)O)CCN(CCC(=O)O)CCC(=O)O','5601':end+'', # overwritten below
 '5602':'O=C(O)CN(CCC(=O)O)CCOCC'+end,'5600':end,
 '5078':end,'2944':'O=C(O)CN(Cc1ccccc1)CC'+end,
 '5127':dtpa(acidpair,arm,(arm,'CCC(=O)O')),'6100':dtpa(acidpair,'CCC(=O)O',acidpair),
 '7685':dtpa(acidpair,amide,acidpair),'5085':dtpa(acidpair,arm,(arm,amide)),'6505':dtpa((arm,amide),arm,(arm,amide)),
 '2425':arms('CCN(CC(=O)O)CCN(CC(=O)O)CCN(CC(=O)O)CC'),
 '6545':macro([arm]*5),'6546':macro([arm]*6),
 '8113':arms('c1ccccc1OCCOc1ccccc1'),'2208':'O=C(O)CN(Cc1ccccc1O)CCN(Cc1ccccc1O)CC(=O)O',
 '3501':'O=C(O)CN(C(C(=O)O)c1ccccc1O)CCN(CC(=O)O)C(C(=O)O)c1ccccc1O',
 '429':'O=C(O)C(c1ccccc1O)NCCNC(c1ccccc1O)C(=O)O',
 '9178':'N(Cc1cccc(C(=O)N(CC)CC)n1)(Cc1cccc(C(=O)N(CC)CC)n1)Cc1cccc(C(=O)N(CC)CC)n1',
}
for k,center in [('5600','c1ccccc1'),('5078','CCO'),('5601','CC')]:
    structures[k]=dtpa(acidpair,center,acidpair)
def mixed_arms(arm2):
    return 'O=C(O)CN('+arm2+')CCN(CC(=O)O)'+arm2
structures.update({
 '5075':mixed_arms('C(CC)C(=O)O'),'5167':mixed_arms('C(C(C)C)C(=O)O'),'5168':mixed_arms('C(CCC)C(=O)O'),
 '7643':'N1(CP(=O)(O)O)CCNCCN(CP(=O)(O)O)CCNCC1',
 '7644':'N1(CP(=O)(O)OCC)CCNCCN(CP(=O)(O)OCC)CCNCC1',
 '3501':'O=C(O)CN(c1ccccc1O)CCN(c1ccccc1O)CC(=O)O',
 '3855':'O=C1C(O)=C(C(=O)O)C(C)=CC=C1',
 '2181':'Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]1O',
 '6915':'N1(CC(=O)O)CCN(CC(=O)O)CCN(CC(=O)O)CC(=O)NCCC(=O)NCC1',
})
def cyclo_pair(size,separation,trans):
    return 'C1[C@H]('+end+')'+'C'*(separation-1)+('[C@@H]' if trans else '[C@H]')+'('+end+')'+'C'*(size-separation-2)+'1'
structures.update({k:cyclo_pair(n,d,t) for k,n,d,t in [
    ('2846',6,1,False),('2847',6,2,False),('2848',6,3,False),('2843',6,3,True),('7929',5,2,True)]})
structures.update({
 '5003':arms('CC(C(C)C)'),'1101':'O=C(O)CCC(C(=O)O)NCCNC(CCC(=O)O)C(=O)O',
 '7301':macro([arm,arm,arm,'C(CO)C(O)CO']),
 '8581':'N1(CC(=O)O)CP(=O)(O)CN(CC(=O)O)CCN(CC(=O)O)CP(=O)(O)CN(CC(=O)O)CC1',
 '6915':'N1(CC(=O)O)CCN(CC(=O)O)CCN(CC(=O)O)C(=O)CNCCCC C1=O'.replace(' ',''),
 '6623':'N1(CC(=O)O)CCN(CC(=O)O)CCN(CC(=O)O)CC(=O)NCCOCCOCCNC(=O)C1',
 '2676':'O=Nc1c(O)ccc2ccc(S(=O)(=O)O)cc12',
 '1594':'Oc1c(N=Nc2ccc(Br)cn2)ccc(N(CCC)CCCS(=O)(=O)O)c1',
 '2587':'C1[C@H](NC(C(=O)O)C(=O)O)[C@@H](NC(C(=O)O)C(=O)O)CCC1',
})
structures['6915']='N1CCN(CC(=O)O)CCNC(=O)CN(CC(=O)O)CCN(CC(=O)O)CC1=O'
structures['1742']=arms('[C@H](C)[C@@H](C)')
structures['3992']=arms('[C@H](C)[C@H](C)')
structures.update({
 '6628':'c12cnccc1', # replaced below with the bis(2,6-pyridyl) macrocycle
 '8941':'n1c2cccc1CN(CC(=O)O)CCN(CC(=O)O)Cc1cccc(n1)CN(CC(=O)O)CCN(CC(=O)O)C2',
 '2609':'O=S(=O)(O)c1ccc2c(N=Nc3ccccc3[As](=O)(O)O)c(O)c(S(=O)(=O)O)cc2c1',
 '1148':'Oc1c(N=Nc2ccccc2[As](=O)(O)O)c(S(=O)(=O)O)cc2cc(S(=O)(=O)O)c(N=Nc3ccccc3[As](=O)(O)O)c(O)c12',
})
structures['6628']='C1=2CNCCNCC3=CC=CC(CNCCNCC(=CC=C1)N2)=N3'
