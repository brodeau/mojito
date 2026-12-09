#!/usr/bin/env python3
# -*- Mode: Python; coding: utf-8; indent-tabs-mode: nil; tab-width: 4 -*-
#
##################################################################

from sys import exit
from os import path
import numpy as np


def _ccw_( pcA, pcB, pcC ):
    '''
        * pcA: coordinates of point A => [y_A,x_A]
        * etc...
    '''
    return (pcC[0]-pcA[0])*(pcB[1]-pcA[1]) > (pcB[0]-pcA[0])*(pcC[1]-pcA[1])

def intersect2Seg( pcA, pcB, pcC, pcD ):
    '''
     Return true if line segments AB and CD intersect

        * pcA: coordinates of point A => [y_A,x_A]
        * etc...
    '''
    return ( _ccw_(pcA,pcC,pcD) != _ccw_(pcB,pcC,pcD) ) and ( _ccw_(pcA,pcB,pcC) != _ccw_(pcA,pcB,pcD) )


def IsQuadCrossed( pQxy ):
    '''
       Is the Quad defined by 4 point coordinates pQxy a  "crossed fucked-up" quadrangle ?
       * pQxy: shape = (4,2)
    '''
    return intersect2Seg( pQxy[0,:], pQxy[1,:], pQxy[2,:], pQxy[3,:] )


def __distAB2__(pC1, pC2):
    ''' Square of the distance between 2 points based on their [x,y] coordinates '''
    xDiff = pC1[0] - pC2[0]
    yDiff = pC1[1] - pC2[1]
    return xDiff*xDiff + yDiff*yDiff


def LengthsOfTriangle(pCoorT):
    ''' The length of the 3 segments defining a triangle given the coordinates of the 3 points '''
    from math import sqrt, acos, pi
    #
    nv = len(pCoorT[:,0]) ; # number of vertices...
    if nv != 3:
        print('ERROR [LengthsOfTriangle]: I am only designed for triangles...', nv); exit(0)

    va = [ __distAB2__(pCoorT[i,:], pCoorT[(i+1)%3,:]) for i in range(nv) ]; # Square of the length of each side
    return np.sqrt(va)


def AnglesOfTriangle(pCoorT):
    ''' The 3 angles of a triangle given the coordinates of the 3 points '''
    from math import sqrt, acos, pi
    #
    nv = len(pCoorT[:,0]) ; # number of vertices...
    if nv != 3:
        print('ERROR [AnglesOfTriangle]: I am only designed for triangles...', nv); exit(0)

    va = [ __distAB2__(pCoorT[i,:], pCoorT[(i+1)%3,:]) for i in range(nv) ]; # Square of the length of each side

    rsa = np.sqrt(va) ; # Length of each side

    # From Cosine law
    vabc = np.array([ acos((va[i]+va[(i+2)%3]-va[(i+1)%3]) / (2*rsa[(i+2)%3]*rsa[i])) for i in range(nv) ])

    return vabc * 180./pi


def AreaOfTriangle(pCoorT):
    ''' Area of a triangle given the coordinates of the 3 points '''
    #
    nv = len(pCoorT[:,0]) ; # number of vertices...
    if nv != 3:
        print('ERROR [AreaOfTriangle]: I am only designed for triangles...') ; exit(0)

    rA = 0.5*(   (pCoorT[0,0]*(pCoorT[1,1] - pCoorT[2,1]))
               + (pCoorT[1,0]*(pCoorT[2,1] - pCoorT[0,1]))
               + (pCoorT[2,0]*(pCoorT[0,1] - pCoorT[1,1])) )
    return rA


def AreaOfQuadrangle( pX4, pY4 ):
    '''
    === Area of a quadrangle from the (x,y) coordinates of its 4 vertices ===
           (see for example Bouchat et al. 2022, Eq.5 )
    # Input:
             * pX4: the 4 x-coordinates (as a length, not longitude!)
             * pY4: the 4 y-coordinates (as a length, not latitude!)
    # Output:
             * the area of the quadrangle
    '''
    if len(pX4[:]) != 4 or len(pY4[:]) != 4:
        print('ERROR [AreaOfQuadrangle]: I am only designed for quadrangles! => 4 vertices!!!')
        exit(0)
    #
    rA = np.sum( np.array([ pX4[k]*pY4[(k+1)%4] - pX4[(k+1)%4]*pY4[k] for k in range(4) ]) )
    #
    return 0.5*rA

def QuadsAreas( pQVcoor ):
    '''
    # Input:
             * pQVcoor: [shape = (nQ,4,2)] the (x,y) coordinates of the 4 vertices of the `nQ` quads
    # Output:
             * the areas of the quadrangles
    '''
    shp = np.shape(pQVcoor)
    if len(shp)!=3:
        print('ERROR [QuadsAreas]: wrong number of dims for `pQVcoor`! =>',len(shp),' we need 3!'); exit(0)
    (nq,n4,n2) = shp
    if n4!=4 or n2!=2:
        print('ERROR [QuadsAreas]: wrong shape for `pQVcoor`!'); exit(0)
    zA = np.zeros(nq) - 9999.
    for i in range(nq):
        zA[i] = AreaOfQuadrangle( pQVcoor[i,:,0] , pQVcoor[i,:,1])
    #
    return zA




def lTisOK( pAngles, pArea=None, anglR=(15.,115.), areaR=(0.,5.e20) ):
    '''
    ###  => returns Boolean: True if the triangle has a "decent" shape!
    ###
    ###  * pAngles: the 3 angles of the triangle in degrees
    '''
    lOK = ( not( np.any(pAngles>anglR[1]) or np.any(pAngles<anglR[0]) ) )
    if lOK and pArea:
        lOK = ( (pArea>areaR[0]) and (pArea<=areaR[1]) )
    return lOK


def lQisOK( pAngles, ratio, pArea=None, ratioD=0.5, anglR=(65.,120.), areaR=(0.,8.e20), areaIdeal=None ):
    '''
    ###     Tells if a quadrangle should be accepted or rejected (outrageously unrectangular shape)
    ###       + gives a score [0-1] (for now based on
    ###     TO DO: add the height/width ratio !!!! (we want somethibg closer to as square than a rectangle)
    ###
    ### Input:
    ###         * pAngles: 1D array containing the 4 vertex angles of the quadrangle [degrees]
    ###         * ratio: max ratio between apparent length and height of the quadrangle
    ###                  =>  >= 1 !!! (a square would give 1)
    ###
    '''
    #print('LOLO [lQisOK]: A, A_min, A_max, A_ideal =',int(pArea), int(areaR[0]), int(areaR[1]), int(areaIdeal), end=' ')
    rscore = -1.
    lOK = ( pArea>0. )
    if lOK:
        lOK = ( not( np.any(pAngles>anglR[1]) or np.any(pAngles<anglR[0]) or ratio-1.>ratioD ) )
    if lOK and pArea:
        lOK = ( pArea>areaR[0] and pArea<areaR[1] )
    if lOK:
        if areaIdeal:
            # We base the score on the deviation from the ideal area:
            rscore = 1. / (1. + 0.001*np.abs(pArea - areaIdeal))
            #print('==> rscore (area) =',round(rscore,4))
        else:
            # We base the score on the angles of the quadrangle:
            rscore = 1. - np.sum( np.abs(pAngles[:] - 90.) ) / (4.*90.) ; # => 0 if perfect
            #print('==> rscore (angles) =',round(rscore,4))
    #print('')
    return lOK, rscore



def QSpecsFrom2T( p3Pnt, pAngl, it1, it2, pCoor, pnam=[] ):
    '''
    ###  Quadrangle specs obtained from "would-merge" the 2 triangles with IDs `it1` and `it2`
    ###
    ###       Note: about the shape pf pCoor and pnam:
    ###             a cloud of `nP` points defines `nT` triangles ! => #fixme? (is it bad to pass the entire `pCoor` ?)
    ###
    ### Input:
    ###         * p3Pnt:   the 3 point IDs forming the triangles, shape: (2,3) | origin: `scipy.Delaunay().simplices`
    ###         * pAngl:   the 3 angles of the triangle,          shape: (2,3)
    ###         * it1, it2: IDs of the two triangles to merge into a quadrangle
    ###         * pCoor:  coordinates of each point,      shape: (nP,2)
    ###         * pnam:   OPTIONAL (DEBUG)  name of each point (string)  , shape: (nP)
    ###
    '''
    from math  import sqrt
    from .util import SortIndicesCCW

    ldebug = ( len(pnam)>0 )

    [vp1, vp2] = p3Pnt[:,:] ; # 3 point IDs forming the vertices of triangle #1 and #2
    [va1, va2] = pAngl[:,:] ; # The 3 angles of each of the 2 triangles:

    v2com     = np.intersect1d( vp1, vp2 )
    IDsingle2 = np.setdiff1d(vp2, vp1) ; # Return the ID of the only point of triangle #2 that does not belong to triangle #1
    v2sol     = np.concatenate([np.setdiff1d(vp1, vp2),IDsingle2]) ; # the 2 points  not part of the "common" segment!
    #                                                                   => 1st one belongs to triangle #1

    jid = IDsingle2[0]
    if ldebug:
        print('   [QSpecsFrom2T()] 4 angles of quad when merge triangles #'+str(it1)+' and #'+str(it2)+':')
        print('   [QSpecsFrom2T()] ==> the 2 vertices in common: ', v2com, '=', [ pnam[i] for i in v2com ])
        print('   [QSpecsFrom2T()] ==> the 2 solitary vertices : ', v2sol, '=', [ pnam[i] for i in v2sol ])
        print('   [QSpecsFrom2T()] ==> point to add to triangle '+str(it1)+' to form a quadrangle is #'+str(jid)+' aka "'+pnam[jid]+'"')

    # Ratio between apparent height and width of the quadrangle
    zcoor_com = np.array([ pCoor[i,:] for i in v2com ])
    zcoor_sol = np.array([ pCoor[i,:] for i in v2sol ])
    Lc11 = sqrt( __distAB2__(zcoor_com[0,:], zcoor_sol[0,:]) )
    Lc21 = sqrt( __distAB2__(zcoor_com[1,:], zcoor_sol[0,:]) )
    Lc12 = sqrt( __distAB2__(zcoor_com[1,:], zcoor_sol[1,:]) )
    Lc22 = sqrt( __distAB2__(zcoor_com[0,:], zcoor_sol[1,:]) )
    rh1 = Lc11+Lc12
    rh2 = Lc21+Lc22
    ratio = max( rh1/rh2 , rh2/rh1 ) ; # it must be >= 1. !!! (square =>1, >1 rectangle-like regardless of the direction)
    del zcoor_com, zcoor_sol, Lc11, Lc21, Lc12, Lc22, rh1, rh2

    # 2 angles associated to the 2 "solitary points":
    va_sol = np.concatenate([ va1[np.where(vp1==v2sol[0])],va2[np.where(vp2==v2sol[1])] ])

    # 2 angles associated for the 2 common points:
    ra1 = np.concatenate([ va1[np.where(vp1==v2com[0])] , va2[np.where(vp2==v2com[0])] ])
    ra2 = np.concatenate([ va1[np.where(vp1==v2com[1])] , va2[np.where(vp2==v2com[1])] ])

    # The four angles of the quadrangle (without any order):
    vIquad, vAquad = np.concatenate([ v2com,v2sol ]), np.concatenate([ [ np.sum(ra1),np.sum(ra2)],va_sol ])

    # Sorting in a counter-clockwize fasion:
    zcoor = np.array( [ pCoor[i,:] for i in vIquad ] )
    vsidx = SortIndicesCCW(zcoor)
    vIquad, vAquad = vIquad[vsidx], vAquad[vsidx]
    zcoor[:] = zcoor[vsidx]

    # Area of the would-be quadrangle:
    zarea = AreaOfQuadrangle( zcoor[:,0], zcoor[:,1] )
    
    if ldebug:
        print('   [QSpecsFrom2T()] ==> area of the would-be quadrangle =',zarea)
        print('   [QSpecsFrom2T()] ==> the 4 angles of the CCW-sorted quadrangle =',vAquad)
        print('   [QSpecsFrom2T()]       ===> for ',[ pnam[i] for i in vIquad ])

    # Return the CCW-sorted points indices and angles for the 4 vertices of the quadrangle, the area of the quads, as well as ratio
    return vIquad, vAquad, zarea, ratio


def TriPntIDs2QuaPntIDs( xPntID ):
    '''
        * xPntID: [ (nQ,4) array of integers] the 4 point IDs composing the Quad,
                  point IDs are those based on the nT points defining the initial triangles
                  from which Quads were built (nQ << nT)

     => RETURNS:
        *
        * zPntID: same as xPntID but point IDs are those based on only the nQ points defining the Quads
    '''
    zPntIDs1D = np.unique( xPntID.flatten() )
    nP = len(zPntIDs1D) ; # number of points that defines the nQ quadrangles
    zPntID = xPntID.copy()
    zPntID[:,:] = -1
    for jP in range(nP):
        ii = zPntIDs1D[jP]
        idx = np.where(xPntID==ii)
        zPntID[idx] = jP

    return np.array( zPntID, dtype=int )


def Tri2Quad( pTRIAs, anglRtri=(15.,115.), ratioD=0.5, anglR=(65.,120.), areaR=(0.,8.e20), areaIdeal=None, idbglev=0 ):
    '''
    ### Attempt to merge triangles into quadrangles:
    ###  Each triangle inside the domain has 3 neighbors, so there are 3 options to merge
    ###  (provided the 3 neighbors are not already merged with someone!)
    ###
    ### RETURNS:
    ## zPxy : [nP,2] array of floats] the coordinates of the nP points that define the Quads
    ## zPIDs : [nP] vector of int] IDs of the points of zPxy (IDs left from the original cloud of points on which triangles are build)
    ## zPtime : [nP] vector of floats] the time of the points of zPxy
    ## zQPQ   : [nQ,4] array of int] the 4 point indices composing the quad, in counter-clockwize
    ## zQname: [nQ]   vector of strings]  a string to identify each quadrangle
    '''
    NbT = pTRIAs.nT
    ivb = idbglev

    NbQ      = 0
    idxTdead = []   ; # IDs of canceled triangles
    idxTused = []   ; # IDs of triangles already in use in a quadrangle
    Quads    = []   ; # Valid quads identified...

    zXY  = pTRIAs.PointXY.copy()      ; # shape: (nP,2)
    zIDs   = pTRIAs.PointIDs.copy()     ; # shape: (nP)
    ztime  = pTRIAs.PointTime.copy()     ; # shape: (nP)
    zcN    = pTRIAs.PointNames.copy()   ; # shape: (nP)
    Z3Pnts = pTRIAs.MeshVrtcPntIdx.copy() ; # shape: (nT,3)
    Znghbs = pTRIAs.NeighborIDs.copy()  ; # shape: (nT,3)
    Zangls = pTRIAs.angles().copy()     ; # shape: (nT,3)
    Zareas = pTRIAs.area().copy()       ; # shape: (nT)

    # Loop along triangles:
    for jT in range(NbT):

        v3pnts  = Z3Pnts[jT,:] ; # the 3 point IDs composing triangle # jT
        vangles = Zangls[jT,:] ; # the 3 angles...
        rarea   = Zareas[jT]

        if ivb>1:
            print('\n **************************************************************')
            print(' *** Focus on triangle #'+str(jT)+' =>',[ zcN[i] for i in v3pnts ],'***')
            print(' **************************************************************')

        # What is an acceptable area range for a triangle (to become part of a  areaR[0] <quadrangle <areaR[1])
        #   => let's be tolerant: `> areaR[0]/3` & `< areaR[1]/1.4` 
        if not lTisOK(vangles, pArea=rarea, anglR=anglRtri, areaR=(areaR[0]/3.,areaR[1]/1.4)):
            ### LOLO RELEASE: use: areaR=(areaR[0]*0.32653,areaR[1]*0.59259) !!! => +- 25 % of the nominal targeted Quad area (with +-12.5% as tolerance on quad size!)!
            if ivb>1: print('       => disregarding this triangle!!! (because of extreme angles or area)')
            idxTdead.append(jT) ; # Cancel this triangle

        elif jT in idxTused:
            if ivb>1: print('       => this triangle is in use in an already defined Quad !')

        else:
            # Triangle `jT` has a "decent" shape and has not been used to build a quad yet
            # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            if ivb>1: print('  ==> its 3 angles are:',vangles[:])

            vtmp   = Znghbs[jT,:]
            vnghbs = vtmp[vtmp >= 0] ; # shrink it, only retain non `-1`-flagged values...
            if ivb>1: print('       => its '+str(len(vnghbs))+' neighbor triangles are:', vnghbs)

            NgbrTvalid = [] ; # ID the valid neighbor triangles, i.e.: not dead, not already in use [REMOVED:, and decent shape]!
            for jN in vnghbs:
                lTok = ( (not jN in idxTdead) and (not jN in idxTused) )
                if lTok:
                    NgbrTvalid.append(jN)
                    if ivb>1: print('          ==> triangle '+str(jN)+' is valid!')
                else:
                    if ivb>1: print('          ==> triangle '+str(jN)+' is NOT valid!')

            if len(NgbrTvalid)>0:
                # `jT` is a valid+available triangle with at least one valid neighbor in `NgbrTvalid`
                #   => need to check which of the neighbors in `NgbrTvalid` gives the best quadrangle!
                if ivb>1: print('       => valid neighbors for triangle #'+str(jT)+':',NgbrTvalid)

                vjNok  = [] ; # stores the neighbor triangles that are ok for forming a "decent" quad
                vscore = [] ; #   => store their score of "OK-ness" !
                xPids  = []
                for jN in NgbrTvalid:
                    if ivb>1: print('          ==> trying neighbor triangle '+str(jN)+':')

                    vInd4V, vAng4V, zA, rat  = QSpecsFrom2T( Z3Pnts[[jT,jN],:], Zangls[[jT,jN],:], jT, jN, zXY, pnam=[] )
                    
                    lQok, score = lQisOK( vAng4V, rat, pArea=zA, ratioD=ratioD, anglR=anglR, areaR=areaR, areaIdeal=areaIdeal )

                    cc = 'does NOT'
                    if lQok:
                        vjNok.append(jN)
                        vscore.append(score)
                        xPids.append(vInd4V)
                        cc = 'does'
                    if ivb>1:
                        print('            ===> "triangles '+str(jT)+'+'+str(jN)+'" '+cc+' give a valid Quad!')
                        if not lQok: print('              ====> the 4 angles + ratio:',vAng4V[:],rat)

                # Now we have to chose the best neighbor triangle to use (based on the score):
                if len(vjNok)>0:
                    if ivb>1: print('       => We have '+str(len(vjNok))+' Quad candidates!')
                    xPids = np.array(xPids)
                    iwin = np.argmax(vscore)
                    jN   = vjNok[iwin] ; # our winner neighbor triangle
                    Quads.append(xPids[iwin,:]) ; # saving the winner Quad!
                    idxTused.append(jT)
                    idxTused.append(jN)
                    NbQ = NbQ+1
                    if ivb>1: print('   ==> New Quad: "triangles '+str(jT)+'+'+str(jN)+'" => ',[zcN[i] for i in xPids[iwin,:]])

            else:
                if ivb>1: print('       => No valid neighbors for this triangle...')

        if ivb>1: print('**************************************************************')
    ## -- for jT in range(NbT) --
    del Z3Pnts, Zangls, Zareas, Znghbs, v3pnts, vangles

    zQPT = np.array(Quads)
    del Quads

    # Following arrays might be returned void if no valid Quad is identified...
    zPxy  = [] ; 
    zPIDs   = [] ; # 
    zPtime  = [] ; # 
    zQpind  = [] ; # the 4 point indices composing the quad, counter-clockwize 
    zQname = [] ; # 

    if NbQ>0:
        # Coordinates of the points in use by Quads!
        zvPntIdx = np.unique( zQPT.flatten() ) ; # isolates the point IDs that are in use by the identified+valid Quads...
        zPxy = np.array([ zXY[i,:] for i in zvPntIdx ])
        zPIDs  = np.array([  zIDs[i]   for i in zvPntIdx ], dtype=int )
        zPtime = np.array([ ztime[i]   for i in zvPntIdx ], dtype=int )
        del zvPntIdx


        zQname = np.array( [ zcN[zQPT[jQ,0]]+'-'+zcN[zQPT[jQ,1]]+'-'+zcN[zQPT[jQ,2]]+'-'+zcN[zQPT[jQ,3]] for jQ in range(NbQ) ],
                            dtype='U32' )

        # Point IDs (from original triangle cloud) are now translated to the points that remains for Quads:
        zQpind = TriPntIDs2QuaPntIDs(zQPT)

        # Some sanity checks:
        if len(idxTused)/2 != NbQ or len(idxTused)%2 !=0:
            print('ERROR [Tri2Quad]: agreement between number of merged triangles and created quads!')
            exit(0)

        if ivb>1: print('\n *** SUMMARY ***')
        if ivb>1:
            print('       => Triangles sucessfully merged into "acceptable" Quads:')
            print('       ==>',idxTused,)
        if ivb>1:
            print('       => Summary about the '+str(NbQ)+' Quads generated:')
            for jQ in range(NbQ):
                print('        * Quad #'+str(jQ)+' => ', zQPT[jQ,:], '('+zQname[jQ]+')')
                if ivb>2:
                    vx = np.array([ zPxy[i,0] for i in zQpind[jQ,:] ])
                    vy = np.array([ zPxy[i,1] for i in zQpind[jQ,:] ])
                    print('     X-coor:', vx[:])
                    print('     Y-coor:', vy[:])

    else:
        print('\n WARNING => No Quads could be generated! :(')
        # Return the empty arrays now: the checks below (crossed quads, negative areas) cannot work
        # on 0 quads (`QuadsAreas()` would stop with a misleading "wrong number of dims" error),
        # and the caller is expected to test for 0 quads and stop with a clear message:
        print('')
        return zPxy, zPIDs, zPtime, zQpind, zQname
    print('')

    
    # Check if some "crossed" quads:
    zQcoor = np.array( [ zPxy[zQpind[jQ,:],:] for jQ in range(NbQ) ]) ; #magic, the (x,y) coor. of the 4 vert. of Quads! shape:(nQ,4,2) !
    for jQ in range(NbQ):
        if IsQuadCrossed( zQcoor[jQ,:,:] ):
            print('WARNING [Tri2Quad()]: we have crossed fucked-up quadrangle!!! => name =',zQname[jQ])
            #zzA = AreaOfQuadrangle( zQcoor[jQ,:,0], zQcoor[jQ,:,1] )
            #print('Area of this quad before correction =', zzA)            
            # Correction: p3 moved to pos#1 (apparently no other bad combinations arise...):
            lOk = False
            ipass = 1
            while not lOk:
                if ipass==1:
                    i1, i2, i3 = 3, 1, 2
                elif ipass==2:
                    i1, i2, i3 = 3, 2, 1
                # Apply the SAME permutation to the point indices (`zQpind`, quad-point frame) and to
                # the point IDs (`zQPT`, triangle-point frame), and build the name from the current
                # `zQPT` row. Before, the name was built from the ORIGINAL order while the indices
                # were permuted from the CURRENT order, so after pass #2 the name did not match the
                # vertex order anymore:
                zQpind[jQ,1:]   = [ zQpind[jQ,i1],   zQpind[jQ,i2],   zQpind[jQ,i3]   ]
                zQPT[jQ,1:]     = [ zQPT[jQ,i1],     zQPT[jQ,i2],     zQPT[jQ,i3]     ]
                zQname[jQ]      = zcN[zQPT[jQ,0]]+'-'+zcN[zQPT[jQ,1]]+'-'+zcN[zQPT[jQ,2]]+'-'+zcN[zQPT[jQ,3]]
                zQcoor[jQ,:,:] = zPxy[zQpind[jQ,:],:] ; # is build upon `zQpind` and `zPxy` !!!
                #
                if IsQuadCrossed( zQcoor[jQ,:,:] ):
                    print('ERROR [Tri2Quad()]: fucked-up Quad #1! Do not know how to fix!'); exit(0)
                # Now, a wrong permutation, while solving the cross-fuck-up, can yield a negative area:
                zzA = AreaOfQuadrangle( zQcoor[jQ,:,0], zQcoor[jQ,:,1] )
                #print('Area of this quad after correction =', zzA)
                lOk = (zzA>0)
                ipass+=1
                if not lOk and ipass==3:
                    print('ERROR [Tri2Quad()]: fucked-up Quad #1! Do not know how to fix!'); exit(0)
            print('WARNING [Tri2Quad()]: fixed! => new name is: ',zQname[jQ],'\n')

    
    # Check if som quads with a negative area (How did they pass through `lQisOK`?) #fixme
    zQcoor = np.array( [ zPxy[zQpind[jQ,:],:] for jQ in range(NbQ) ]) ; #magic, the (x,y) coordinates of the 4 vert. of each Quad!
    zareas = QuadsAreas( zQcoor )
    if np.any(zareas<0.):        
        (idxFU,) = np.where(zareas<0.)
        print('ERROR [Tri2Quad]: we have '+str(len(idxFU))+' quads with a negative area!')
        print('    * quads with following indices:',idxFU)
        print('    * area(s) => ', zareas[idxFU])
        print('    * name(s) => ', zQname[idxFU])
        print('   => fix `mjt.Tri2Quad` so these do not go through!!!')
        exit(0)
            
    return zPxy, zPIDs, zPtime, zQpind, zQname


def CancelQuadVrtcTDev( pPxy, pPids, pTime, pQpnts, pQnam, t_dev_cancel, mode='stdev', lExitIfNone=True ):
    '''
    #
    # Get rid of quadrangles that have excessively asynchronous vertices:
    #  * t_dev_cancel: maximum time deviation allowed accros the 4 vertices of a quadrangle [s]
    #  * lExitIfNone:  if True (old behavior) stop the program when no quad is left,
    #                  if False return empty arrays instead (`QuadMesh2Rec()` uses this for each
    #                  time group of points, a group without valid quads must not stop everything)
    #
    '''
    from .util import StdDev
    from .polygons import KeepSpcfdQuads
    #
    if not mode in ['stdev','maxdiff']:
        print('ERROR [CancelQuadVrtcTDev()]: mode "'+mode+'" is unknown!'); exit(0)
    #
    (nQ,_) = np.shape(pQpnts)
    zQVtime = np.array([ pTime[i] for i in pQpnts ]) ; # => same shape as `pQpnts` !
    idxQkeep = []
    std_max = 0.
    for jQ in range(nQ):
        z4t = zQVtime[jQ,:]
        if mode=='stdev':
            zstd = StdDev( np.mean(z4t), z4t )
            if zstd < t_dev_cancel:
                idxQkeep.append(jQ)
        #
        elif mode=='maxdiff':
            diff_max = np.max(z4t) - np.min(z4t)
            if diff_max < t_dev_cancel:
                idxQkeep.append(jQ)
    #
    idxQkeep = np.array( idxQkeep , dtype=int )
    nQn = len(idxQkeep)
    if nQn<=0:
        if not lExitIfNone:
            # No quad left: return empty arrays (same types as the normal output) instead of stopping:
            print(' * [CancelQuadVrtcTDev()]: 0 quads left!!! => returning empty arrays!')
            return np.zeros((0,2)), np.zeros(0,dtype=int), np.zeros(0,dtype=int), np.zeros((0,4),dtype=int), \
                   np.zeros(0,dtype='U32'), np.zeros(0,dtype=int), np.zeros(0,dtype=int)
        print(' * [CancelQuadVrtcTDev()]: 0 quads left!!! => exiting!!!'); exit(0)
    if nQn<nQ:
        # Some Quads must be cancelled!!!!
        print(' * [CancelQuadVrtcTDev()]: we shall cancel '+str(nQ-nQn)+' quads /'+str(nQ)+
              ' because excessive time dev. accros the 4 vertices (>'+str(int(t_dev_cancel/60.))+' min)')
        zPxy, zPids, zTime, zQpnts, zQnam, idxPkeep = KeepSpcfdQuads( idxQkeep, pPxy, pPids, pTime, pQpnts, pQnam )
        #
        return zPxy, zPids, zTime, zQpnts, zQnam, idxQkeep, idxPkeep
    else:        
        return pPxy, pPids, pTime, pQpnts, pQnam, [], [] ; # Nothing canceled!



def CancelQuadNegArea( pPxy, pPids, pTime, pQpnts, pQnam ):
    '''
    #
    # Get rid of quadrangles that have a negative area
    # => we should pass the list of problematic jQs and treat only them!!! #fixme!
    #
    '''
    from .polygons import KeepSpcfdQuads
    #
    (nQ,_) = np.shape(pQpnts)
    zQcoor = np.array( [pPxy[pQpnts[jQ,:],:] for jQ in range(nQ) ])    
    idxQkeep = []
    for jQ in range(nQ):
        zzA = AreaOfQuadrangle( zQcoor[jQ,:,0], zQcoor[jQ,:,1] )
        if zzA>0.:
            idxQkeep.append(jQ)
    idxQkeep = np.array( idxQkeep , dtype=int )
    nQn = len(idxQkeep)
    if nQn<=0:
        print(' * [CancelQuadNegArea()]: 0 quads left!!! => exiting!!!'); exit(0)
    if nQn<nQ:
        # Some Quads must be cancelled!!!!
        print(' * [CancelQuadNegArea()]: we shall cancel '+str(nQ-nQn)+' quads /'+str(nQ)+' because of negative area!')
        zPxy, zPids, zTime, zQpnts, zQnam, idxPkeep = KeepSpcfdQuads( idxQkeep, pPxy, pPids, pTime, pQpnts, pQnam )
        return zPxy, zPids, zTime, zQpnts, zQnam, idxQkeep, idxPkeep
    else:        
        return pPxy, pPids, pTime, pQpnts, pQnam, [], [] ; # Nothing canceled!


    
def PDVfromPos( pdt, pXY1, pXY2, pA1, pA2,  xtime1=[], xtime2=[], iverbose=0 ):
    '''
        Computes spatial (x,y) partial derivatives of the velocity vector.
        The velocity vector is constructed from the two consecutive X,Y positions
        given as `pXY1, pXY2`...
          --- `nq` is the number of quadrangles provided ---
        * pdt        : time interval between the 2 consecutive position time [s]
        * pXY1, pXY2 : shape=(nq,4,2), the two consecutive X,Y positions of the 4 vertices of each quad [km]
        * pA1,  pA2  : shape=(nq),     the two consecutive areas of each quad [km^2]
        * ( xtime1, xtime2 ): shape=(nq,4), time [s] for each point of each quadrangle

       Note???: keeping calculated velocities in km/s rather is in theory not a problem because, since A is in km^2, 
                in computation of strain rates these 2 cancel each other...

    '''
    #
    (nq,n4,n2) = np.shape(pXY1)
    if n4!=4 or n2!=2: print('ERROR [PDVfromPos()]: wrong shape for `pXY1`!'); exit(0)
    if np.shape(pXY2)!=(nq,n4,n2): print('ERROR [PDVfromPos()]: `pXY1` & `pXY2` do not agree in shape!'); exit(0)
    if np.shape(pA1 )!=(nq,) or np.shape(pA2)!=(nq,): print('ERROR [PDVfromPos()]: wrong shape for `pA1` or `pA2`!'); exit(0)

    
    # Velocities at the 4 vertices at center of time interval:
    if np.shape(xtime1)==(nq,n4) and np.shape(xtime2)==(nq,n4):
        print('   * [PDVfromPos()]: using accurate time of points for `dt` in estimate of velocities!')                        
        zdt = xtime2.copy() * 0.
        zdt = xtime2[:,:]-xtime1[:,:]
        #
        if np.any(zdt==0.):
            from .util import epoch2clock
            (idxBad,_) = np.where(zdt==0.)
            for jq in idxBad:
                print('  ==> jq, zdt[jq,0], xtime1[jq,0], xtime2[jq,0]=', zdt[jq,0], epoch2clock(xtime1[jq,0]), epoch2clock(xtime2[jq,0]) )
            print(' ERROR [PDVfromPos]: `xtime1` and `xtime2` are identical for some points!!! (see above!)')
            exit(0)
        #
        zU = np.array( [ (pXY2[:,k,0] - pXY1[:,k,0])/zdt[:,k] for k in range(4) ] ).T ; # 1000 because X,Y in km !!!
        zV = np.array( [ (pXY2[:,k,1] - pXY1[:,k,1])/zdt[:,k] for k in range(4) ] ).T ; # 1000 because X,Y in km !!!
        del zdt
    else:
        # Using provided `pdt` rather than exact time difference between points:
        zU = np.array( [  pXY2[:,k,0] - pXY1[:,k,0]           for k in range(4) ] ).T / pdt ; # 1000 because X,Y in km !!!
        zV = np.array( [  pXY2[:,k,1] - pXY1[:,k,1]           for k in range(4) ] ).T / pdt ; # 1000 because X,Y in km !!!

    # Positions of the 4 vertices of each quad at center of time interval:
    zX , zY = np.zeros((nq,4)) , np.zeros((nq,4))
    zX = 0.5*( pXY1[:,:,0] + pXY2[:,:,0] )
    zY = 0.5*( pXY1[:,:,1] + pXY2[:,:,1] )

    # Area of quadrangles at center of time interval:
    # Green's theorem: the contour sums below use the vertices at the center of the time interval
    # (`zX`,`zY`), so they must be divided by the area of THIS same quad, computed from the same
    # vertices. Before, the area at time 1 (`pA1`) was used, which biased the derivatives by about
    # (A_mid-A1)/A1 ~ 0.5*div*dt (with the sign of the divergence). `pA1`,`pA2` are not used anymore
    # but kept in the arguments so that the callers do not change:
    zA = np.zeros(nq) - 999.
    zA[:] = QuadsAreas( np.stack( [zX,zY], axis=2 ) ) ; # shape of input: (nq,4,2) [km^2]
    if iverbose>1:
        print('')
        for jQ in range(0,nq,100):
            print('  areas =',np.round(zA[jQ],3),'km^2, U =',np.round(zU[jQ,:],5),'m/s, V =',np.round(zV[jQ,:],5),'m/s')
    
    # Partial derivatives:
    #  --- the fact that units for coordinates was km and for area km^2 has no importance because it cancels out,
    #      we are looking to something in [s-1]
    zdUdxy = np.zeros((nq,2))
    zdVdxy = np.zeros((nq,2))
    for jQ in range(nq):
        zd = 1./(2.*zA[jQ])
        zdUdxy[jQ,0] =  np.sum( np.array([ (zU[jQ,(k+1)%4] + zU[jQ,k]) * (zY[jQ,(k+1)%4] - zY[jQ,k]) for k in range(4) ]) ) * zd
        zdUdxy[jQ,1] = -np.sum( np.array([ (zU[jQ,(k+1)%4] + zU[jQ,k]) * (zX[jQ,(k+1)%4] - zX[jQ,k]) for k in range(4) ]) ) * zd
        zdVdxy[jQ,0] =  np.sum( np.array([ (zV[jQ,(k+1)%4] + zV[jQ,k]) * (zY[jQ,(k+1)%4] - zY[jQ,k]) for k in range(4) ]) ) * zd
        zdVdxy[jQ,1] = -np.sum( np.array([ (zV[jQ,(k+1)%4] + zV[jQ,k]) * (zX[jQ,(k+1)%4] - zX[jQ,k]) for k in range(4) ]) ) * zd

    if iverbose>1:
        for jQ in range(0,nq,100):
            print('  dU/dx =',zdUdxy[jQ,0],'1/s, dU/dy =',zdUdxy[jQ,1],'1/s')
            print('  dV/dx =',zdVdxy[jQ,0],'1/s, dV/dy =',zdVdxy[jQ,1],'1/s\n')

    return zX, zY, 1000.*zU, 1000.*zV, zdUdxy, zdVdxy, zA


def DivPDV( pdUdxy, pdVdxy ):
    # Divergence aka invariant SigmaI
    return pdUdxy[:,0] + pdVdxy[:,1]

def ShearPDV( pdUdxy, pdVdxy ):
    # Maximum Shear Strain Rate aka invariant SigmaII
    ztp1 = pdUdxy[:,0] - pdVdxy[:,1]
    ztp2 = pdUdxy[:,1] + pdVdxy[:,0]
    return np.sqrt( ztp1*ztp1 + ztp2*ztp2 )

def Shear2PDV( pdUdxy, pdVdxy ):
    # Square of the Maximum Shear Strain Rate aka invariant SigmaII
    ztp1 = pdUdxy[:,0] - pdVdxy[:,1]
    ztp2 = pdUdxy[:,1] + pdVdxy[:,0]
    return ztp1*ztp1 + ztp2*ztp2





def rJIrJJtoCoord( pJJs, pJIs, pIDs, plon_t, plon_u, plat_t, plat_v ):
    '''
        Get `ji,jj` from trackmice trajectories and convert it to Cartesian coordinates in km
    '''
    #
    (nB,) = np.shape(pIDs)
    if len(pJJs)!=nB or len(pJIs)!=nB:
        print('ERROR [rJIrJJtoCoord()]: len(pJJs)!=nB or len(pJIs)!=nB'); exit(0)
    zlon, zlat = np.zeros(nB), np.zeros(nB)
    
    for jb in range(nB):
        rjj, rji = pJJs[jb], pJIs[jb]

        jj, rj = int(rjj)-1, rjj%1.   ; # F2C !
        ji, ri = int(rji)-1, rji%1.   ; # F2C !
        # #fixme: I'm still not sure whether 0.5 means T point or U,V point !!! => find out !!!
        ####      => for now, assume T is at 0 and U is at 0.5 (that might be the opposite...)

        #  --  working with geographic coordinates rather than cartesian coordinates...
        if ri <= 0.5:
            # 0<=ri<=0.5 ==> then we must interpolate between T_i and U_i:
            rlon = 2.*(0.5-ri)*plon_t[jj,ji] + 2.*ri*plon_u[jj,ji]
        else:
            # 0.5<ri<1 ==> then we must interpolate between U_i and T_i+1:
            rlon = 2.*(1.-ri)*plon_u[jj,ji] + 2*(ri-0.5)*plon_t[jj,ji+1]

        if rj <= 0.5:
            # 0<=rj<=0.5 ==> then we must interpolate between T_j and V_j:
            rlat = 2.*(0.5-rj)*plat_t[jj,ji] + 2.*rj*plat_v[jj,ji]
        else:
            # 0.5<rj<1 ==> then we must interpolate between V_j and T_j+1:
            rlat = 2.*(1.-rj)*plat_v[jj,ji] + 2*(rj-0.5)*plat_t[jj+1,ji]

        zlon[jb] = rlon
        zlat[jb] = rlat

    # Conversion from Geo coordinates lon,lat to Cartesian `NorthPolarStereo` projection in [km]
    from cartopy.crs import PlateCarree, NorthPolarStereo
    crs_src = PlateCarree()
    crs_trg = NorthPolarStereo(central_longitude=-45, true_scale_latitude=70) ; # that's (lon,lat) to (x,y) RGPS ! (info from Anton)
    zx,zy,_ = crs_trg.transform_points(crs_src, zlon, zlat).T

    zCCoor = np.array( [  zx ,  zy  ] ).T / 1000. ; #  Cartesian coordinates [km]
    zGCoor = np.array( [ zlon, zlat ] ).T         ; # Geographic coordinates [degrees]
    
    return zGCoor, zCCoor







def MaskCoastal( pGC, mask=[], rMinDistLand=100, fNCdist2coast='dist2coast_4deg_North.nc', convArray='F' ):
    '''
        * pGC: shape(n,2) => coordinates in the form [ lon, lat ] if convArray='F' or [ lat, lon ] if convArray='C' !
        * rMinDistLand: minimum distance to coast allowed [km]
        * fNCdist2coast   : netCDF file containing "distance to coast" info
    
        RETURNS: mask==0 for buoys that must be deleted....
    '''
    from .ncio import LoadDist2CoastNC
    from .util import Dist2Coast
    #
    if (not path.exists(fNCdist2coast)):
        print('ERROR [MaskCoastal()]: provide '+fNCdist2coast+' does not exist!!!'); exit(0)        
    if rMinDistLand<=0:
        print('ERROR [MaskCoastal()]: rMinDistLand<=0 !!!'); exit(0)

    (nB,_) = np.shape(pGC)
    zcoor = np.zeros(np.shape(pGC))    
    if convArray == 'C':
        zcoor[:,:] = np.array( [ pGC[:,1], pGC[:,0] ] ).T
    else:
        zcoor[:,:] = np.array( pGC )
    
    mask1d = np.zeros(nB, dtype='i1') + 1
    if np.shape(mask) == (nB,):
        mask1d[:] = mask[:]            
        
    vlon_dist, vlat_dist, xdist = LoadDist2CoastNC( fNCdist2coast ) ; # Load `distance to coast` data...

    for jb in range(nB):
        if mask1d[jb]==1:
            rD = Dist2Coast( zcoor[jb,0], zcoor[jb,1], vlon_dist, vlat_dist, xdist )
            if rD < rMinDistLand:
                mask1d[jb] = 0
    
    nBn = np.sum(mask1d)
    print('   +++ [MaskCoastal()]: found '+str(nB-nBn)+' buoys to remove due to excessive shore proximity!')
    
    return mask1d





def ShrinkArrays( pmask, pNam, pIDs, pGC, pXY, ptime, recAxis=2 ):
    '''
        RETURNS: shrinked version of input arrays
                 => all elements corresponding to points where
                    mask==0 are deleted!
       * pmask, pNam, pIDs => shape = (nP)
       * pGC, pXY          => shape = (nP,2,nrec)

    '''
    cEM = 'ERROR [geomesh.ShrinkArrays()]:'
    
    nBi = len(pmask) ; # number of initial points
    
    if len(pIDs)!=nBi or len(pNam)!=nBi:
        print(cEM+' shape problem => `len(pIDs)!=nBi or len(pNam)!=nBi` !!!,',nBi, len(pIDs),len(pNam)); exit(0)
    if recAxis==2:
        (nP,nd,nrec) = np.shape(pXY)
        (nt1,ntr)    = np.shape(ptime)
    elif recAxis==0:
        (nrec,nP,nd) = np.shape(pXY)
        (ntr,nt1)    = np.shape(ptime)
    if nP!=nBi or nd!=2: 
        print(cEM+' shape problem => `nP!=nBi or nd!=2` !!!, ',nBi,nP,nd); exit(0)
    if np.shape(pXY)!=np.shape(pGC):
        print(cEM+' shape problem => `shape(pXY)!=shape(pGC)` !!!'); exit(0)                        
    if (nt1,ntr)!=(nP,nrec):
        print(cEM+' shape problem => `shape(ptime)!=(nP,nrec)` !!!'); exit(0)
        
    nBo  = np.sum(pmask) ; # number of points to keep
    zIDs = np.zeros( nBo, dtype=int  )
    zNam = np.zeros( nBo, dtype='U32')
    if recAxis==2:
        zGC = np.zeros((nBo,2,nrec))
        zXY = np.zeros((nBo,2,nrec))
        ztm = np.zeros((nBo,nrec))
    elif recAxis==0:
        zGC = np.zeros((nrec,nBo,2))
        zXY = np.zeros((nrec,nBo,2))
        ztm = np.zeros((nrec,nBo  ))

    jBo = -1
    for jB in range(nBi):
        if pmask[jB] == 1:
            jBo = jBo+1
            zNam[jBo] = pNam[jB]            
            zIDs[jBo] = pIDs[jB]
            for jr in range(nrec):
                if recAxis==2:
                    zGC[jBo,:,jr] =   pGC[jB,:,jr]
                    zXY[jBo,:,jr] =   pXY[jB,:,jr]
                    ztm[jBo,  jr] = ptime[jB  ,jr]
                elif recAxis==0:
                    zGC[jr,jBo,:] =   pGC[jr,jB,:]
                    zXY[jr,jBo,:] =   pXY[jr,jB,:]
                    ztm[jr,jBo  ] = ptime[jr,jB  ]
                    
    return zNam, zIDs, zGC, zXY, ztm



def QuadStat( kr, QD, resolkm=None, tolArea=None ):

    from .util import StdDev
    
    # Some info about the spatial scales of quadrangles:
    print('\n *** About quadrangles at record #'+str(kr)+':')
    zsides = QD.lengths()
    zareas = QD.area()

    if np.any(zareas<=0):
        print('ERROR [QuadStat()]: there are quads with a negative area :(')
        (idxFU,) = np.where( zareas<0 )
        print('  ==> '+str(len(idxFU))+' of such quads!')
        exit(0)
    
    if np.isnan(zareas).any():
        print('ERROR [QuadStat()]: there are "NANs" in `zarea`!!!!'); exit(0)
    zscale = np.sqrt(zareas)
    rl_average_side = np.mean(zsides)
    rl_average_scal = np.mean(zscale)
    rl_stdev_scal   = StdDev(rl_average_scal, zscale)
    rl_average_area = np.mean(zareas)
    print('  Quads @ rec '+str(kr)+' ==> scale: mean, StDev, min, max =',round(rl_average_scal,3), round(rl_stdev_scal,2),
          round(np.min(zscale),2), round(np.max(zscale),3),' km')
    print('  Quads @ rec '+str(kr)+' ==> average side length is '+str(round(rl_average_side,3))+' km')
    print('  Quads @ rec '+str(kr)+' ==> average area is '+str(round(rl_average_area,1))+' km^2')
    del zareas, zsides, zscale
    #
    if resolkm and tolArea:
        zdev = abs(rl_average_scal-resolkm)
        if zdev > tolArea:
            print(' ERROR [QuadStat()]: the mean scale is too different from the '+str(resolkm)
                  +'km expected!!! (dev.=',round(zdev,2),' tol. = '+str(tolArea)+'km)')
            exit(0)
    #
    return 0



def TimeGroups2Rec( ptim, t_tol ):
    '''
       Splits a 2-record cloud of points into groups of points whose times are consistent at BOTH records.
       Used to build quadrangles separately in each group (one Delaunay per group): with RGPS, a batch
       mixes points from several SAR images (each image has a single time); a quadrangle needs vertex
       times that differ by less than `t_tol` at both records (`CancelQuadVrtcTDev(mode='maxdiff')`),
       so a single Delaunay on the whole batch builds, along the borders between images, triangles that
       mix images and can never give a valid quadrangle, while the points could have made valid ones
       with points of their own image.

       Method: sort the points by time at the 1st record and cut where the gap between 2 consecutive
       times is >= `t_tol`; then do the same inside each group with the times at the 2nd record.
       => 2 points in different groups always have times that differ by >= `t_tol` at one of the records,
          so they could not be in the same valid quadrangle anyway: no valid quadrangle is lost.

       * ptim:  (nP,2) time of each point at the 2 records [s]
       * t_tol: time tolerance [s] (`cfg.rc_t_dev_cancel`)
       Returns: list of 1D arrays of point indices, one per group
    '''
    def _split_( pidx, pt ):
        # Split the points `pidx` (indices) based on their times `pt[pidx]`:
        zo  = pidx[np.argsort( pt[pidx], kind='stable' )]
        zts = pt[zo]
        icut = np.where( np.diff(zts) >= t_tol )[0] + 1
        return np.split( zo, icut )
    #
    vgrp = []
    for zg1 in _split_( np.arange(np.shape(ptim)[0]), ptim[:,0] ):
        vgrp.extend( _split_( zg1, ptim[:,1] ) )
    return vgrp



def _QuadsAtRec1_( pXY, pIDs, ptim, pPnm, corigin, reskm, mode_ctl_vrtc, lExitIfNone=True, idebug=0 ):
    '''
       Part of `QuadMesh2Rec()`, done on a set of points at the 1st record (all the points of the batch,
       or one time group): Delaunay triangulation => triangles merged into quadrangles (`Tri2Quad()`)
       => for RGPS, removal of the quads with too much time deviation across their 4 vertices.
       Code moved from `generate_quad_mesh.py` without change in the logic.

       * pXY: (nP,2) coordinates [km], pIDs: (nP) IDs, ptim: (nP) times [s], pPnm: (nP) names of the points
       Returns: xPxy, vPids, vTime, xQpnts, vQnam (as `Tri2Quad()`), or `None` if no quad could be built
    '''
    from scipy.spatial import Delaunay
    from .         import config as cfg
    from .polygons import Triangle

    zXY, zIDs, ztim, zPnm = pXY.copy(), pIDs.copy(), ptim.copy(), pPnm.copy()
    NbP = len(zIDs)

    # Generating triangular meshes out of the cloud of points for 1st record:
    lOK = False
    while not lOK:

        TRI = Delaunay(zXY)

        xTpnts = TRI.simplices.copy() ; # shape = (Nbt,3) A simplex of 2nd order is a triangle! *_*
        (NbT,_) = np.shape(xTpnts) ; # NbT => number of triangles
        xNeighborIDs = TRI.neighbors.copy() ;  # shape = (Nbt,3)

        # For some reasons, here, `xTpnts` can involve less points than the number of points
        # fed into Delaunay (zXY), if it is the case we have to shrink `zXY`, `zIDs`, `zPnm`, `ztim`
        # accordingly, and do the triangulation again...
        PntIdxInUse = np.unique( xTpnts.flatten() )
        NbPnew      = len(PntIdxInUse)
        lOK = ( NbPnew == NbP )

        if not lOK:
            if NbPnew > NbP:
                print('ERROR [_QuadsAtRec1_()]: `NbPnew > NbP` !!!'); exit(0)
            print('\n *** Need to cancel the '+str(NbP-NbPnew)+' points that vanished in Delaunay triangulation!')
            zXY, zIDs, ztim, zPnm = zXY[PntIdxInUse,:], zIDs[PntIdxInUse], ztim[PntIdxInUse], zPnm[PntIdxInUse]
            NbP = NbPnew
            print('      => done! Only '+str(NbP)+' points left in the game...')

        del PntIdxInUse, NbPnew

    ### while not lOK
    print('\n *** We have '+str(NbT)+' triangles!')

    # Conversion to the `Triangle` class:
    TRIAS = Triangle( zXY, xTpnts, xNeighborIDs, zIDs, ztim, zPnm, origin=corigin )
    del xTpnts, xNeighborIDs, TRI

    # Merge triangles into quadrangles:
    zA_ideal = reskm*reskm ; # ideal Area of quadrangles to build!
    xPxy1, vPids1, vTime1, xQpnts1, vQnam1 = Tri2Quad( TRIAS, anglRtri=(cfg.rc_Tang_min,cfg.rc_Tang_max),
                                                       ratioD=cfg.rc_dRatio_max, anglR=(cfg.rc_Qang_min,cfg.rc_Qang_max),
                                                       areaR=(cfg.rc_Qarea_min,cfg.rc_Qarea_max), areaIdeal=zA_ideal,
                                                       idbglev=idebug )
    del TRIAS

    lquit = ( np.shape(xPxy1)==(0,) or np.shape(xQpnts1)==(0,) )
    if not lquit:
        (nbP,_), (nbQ,_) = np.shape(xPxy1), np.shape(xQpnts1)
        lquit = (nbQ<=0)
    if lquit:
        print('\n *** 0 quads from triangles!')
        return None

    print('\n *** After `Tri2Quad()`: we have '+str(nbQ)+' quadrangles out of '+str(nbP)+' points!\n')

    if corigin == 'RGPS':
        nbQo,nbPo = nbQ,nbP
        # Check if time deviation accros the 4 vertices of a quadrangle is too large, and cancel it if so...
        xPxy1, vPids1, vTime1, xQpnts1, vQnam1, _, _ = CancelQuadVrtcTDev( xPxy1, vPids1, vTime1, xQpnts1, vQnam1,
                                                                            cfg.rc_t_dev_cancel, mode=mode_ctl_vrtc,
                                                                            lExitIfNone=lExitIfNone )
        (nbP,_), (nbQ,_) = np.shape(xPxy1), np.shape(xQpnts1)
        print(' *** '+str(nbQo-nbQ)+' quads ('+str(nbPo-nbP)+' points) were supressed for inconsistent time across vertices! (t_dev<'
              +str(round(cfg.rc_t_dev_cancel/3600.,3))+'h)')
        if nbQ==0:
            return None

    return xPxy1, vPids1, vTime1, xQpnts1, vQnam1



def QuadMesh2Rec( pCLD, reskm, lGroupTime=True, mode_ctl_vrtc='maxdiff', idebug=0 ):
    '''
       Builds the quadrangular meshes of a 2-record cloud of points: quads are built at the 1st record
       and the same quads are followed at the 2nd record. This is the code of the `__main__` of
       `generate_quad_mesh.py`, moved here without any change in the logic, except the option `lGroupTime`.

       `config.initialize(mode)` and `config.updateConfig4Scale(reskm, mode)` must have been called by the
       caller before (they set all the `cfg.*` values used here).

       Input:
        * pCLD:  a `Cloud2R` object (for example from `util.CoarsifyCloud()`)
        * reskm: nominal scale of the quads [km]
        * lGroupTime: True  => one Delaunay triangulation per group of points with consistent times at both
                               records (`TimeGroups2Rec()` with `cfg.rc_t_dev_cancel`): more valid quads (RGPS)
                      False => old behavior of `generate_quad_mesh.py`: one Delaunay on all the points
        * mode_ctl_vrtc: how the time deviation across the 4 vertices of a quad is measured ('maxdiff' as before)
       Returns:
        * QUADS1, QUADS2: the 2 `Quadrangle` objects (1st and 2nd record), same as the 2 `Q-mesh_*.npz` files
          that `generate_quad_mesh.py` saved, or `None` if no quad could be built (the old script then
          stopped without writing any file)
    '''
    from .         import config as cfg
    from .polygons import Quadrangle, RecycleQuads, KeepSpcfdQuads
    from .util     import epoch2clock as e2c
    # Error raised by the Delaunay triangulation (qhull) on a degenerate set of points (its location
    # depends on the scipy version):
    try:
        from scipy.spatial import QhullError
    except ImportError:
        from scipy.spatial.qhull import QhullError

    corigin = pCLD.origin
    NbP     = pCLD.nP

    if NbP<4:
        print('\n *** [QuadMesh2Rec()]: only '+str(NbP)+' points in the cloud! => no quads!')
        return None

    zA_ideal = reskm*reskm ; # ideal Area of quadrangles to build!
    print('\n *** Max time deviation accepted across vertices of a Quad: `rc_t_dev_cancel` =',cfg.rc_t_dev_cancel,'s')
    print('\n *** Will only retain quadrangles with an area comprised between '
          +str(round(cfg.rc_Qarea_min,1))+' km^2 and '+str(round(cfg.rc_Qarea_max,1))+' km^2, Nominal='+str(zA_ideal)+'km^2')
    print('       + min and max angles, and ratio dev:', cfg.rc_Qang_min, cfg.rc_Qang_max, cfg.rc_dRatio_max)

    # Work on copies of the data of the cloud ('F' convention: (nP,2,Nrec) and (nP,Nrec)):
    vdate = pCLD.vdate.copy()
    vIDs  = pCLD.vIDs.copy()
    zGC   = pCLD.xGC.copy()
    zXY   = pCLD.xXY.copy()
    zmsk  = pCLD.xmsk.copy()
    ztim  = pCLD.xtim.copy()

    # Need some calendar info:
    NbDays = int( (vdate[1] - vdate[0]) / cfg.rc_day2sec )
    print('    *  start and End dates => '+e2c(vdate[0])+' -- '+e2c(vdate[-1]),' | number of buoys =>',np.sum(zmsk[:,0]), np.sum(zmsk[:,1]))
    print('        ==> nb of days =', NbDays)

    # Keep only the points that are valid (mask==1) at BOTH records.
    # A masked position is read as `FillValue` (-9999 km), so a point masked at one record would otherwise
    # be used in the triangulation and in the quads with a fake position. A deformation needs the position
    # at both records anyway. This is done before the time controls below, because the time of a masked
    # point is not valid either:
    zmsk2 = zmsk[:,0]*zmsk[:,1]
    NbPv  = np.sum(zmsk2)
    if NbPv < NbP:
        print('\n *** Removing the '+str(NbP-NbPv)+' points that are masked at one of the 2 records!')
        zPnmTmp = np.array( [ str(i) for i in vIDs ], dtype='U32' )
        _, vIDs, zGC, zXY, ztim = ShrinkArrays( zmsk2, zPnmTmp, vIDs, zGC, zXY, ztim, recAxis=2 )
        del zPnmTmp
        NbP = NbPv
        print('      => done! Only '+str(NbP)+' points left in the game...')
    del zmsk2, NbPv
    if NbP<4:
        print('\n *** [QuadMesh2Rec()]: only '+str(NbP)+' points valid at both records! => no quads!')
        return None

    # Some sanity controls on time:
    zdt = vdate[1] - vdate[0]
    print('     => based on these 2 dates the "mean" `dt` =',round(zdt/(3600*24),1),' days')
    zzt = ztim[:,1] - ztim[:,0]
    if np.any( zzt == 0. ):
        print('ERROR [QuadMesh2Rec()]: some identical times in the 1st and 2nd records!!!'); exit(0)
    del zzt

    zPnm = np.array( [ str(i) for i in vIDs ], dtype='U32' ) ; # Name for each point, based on 1st record...

    # Same date string as in the old script for both Quadrangle objects (it used the date of the 2nd
    # record for both, as `cdats` was updated before `QUADS1` was built):
    cdats = e2c(vdate[1])

    ##############
    # 1st record #
    ##############
    jr = 0

    if lGroupTime:
        # One Delaunay triangulation per group of points with consistent times at both records,
        # then all the quads of all the groups are put together:
        vgrp = TimeGroups2Rec( ztim, cfg.rc_t_dev_cancel )
        print('\n *** Points split into '+str(len(vgrp))+' groups of consistent time at both records (tolerance = '
              +str(cfg.rc_t_dev_cancel)+' s)')
        lPxy, lPids, lTime, lQpnts, lQnam = [], [], [], [], []
        iPoff = 0 ; # offset of point indices of the current group in the arrays put together
        for zg in vgrp:
            if len(zg) < 4: continue ; # cannot make any quad
            try:
                zres = _QuadsAtRec1_( zXY[zg,:,jr], vIDs[zg], ztim[zg,jr], zPnm[zg], corigin, reskm, mode_ctl_vrtc,
                                      lExitIfNone=False, idebug=idebug )
            except QhullError as zerr:
                # Delaunay can fail on a degenerate group (for example all points aligned): no quad from it
                print('\n *** [QuadMesh2Rec()]: no triangulation possible for a group of '+str(len(zg))+' points ('+str(zerr)[:80]+')')
                zres = None
            if zres is None: continue
            zPxy, zPids, zTime, zQpnts, zQnam = zres
            lPxy.append(zPxy) ; lPids.append(zPids) ; lTime.append(zTime)
            lQpnts.append(zQpnts + iPoff) ; lQnam.append(zQnam)
            iPoff += len(zPids)
        if len(lQpnts)==0:
            print('\n *** [QuadMesh2Rec()]: 0 quads from triangles in all the groups! => no quads!')
            return None
        xPxy1, vPids1, vTime1 = np.concatenate(lPxy,axis=0), np.concatenate(lPids), np.concatenate(lTime)
        xQpnts1, vQnam1       = np.concatenate(lQpnts,axis=0), np.concatenate(lQnam)
        del lPxy, lPids, lTime, lQpnts, lQnam
        if len(np.unique(vPids1)) != len(vPids1):
            print('ERROR [QuadMesh2Rec()]: the same point is used in 2 groups!'); exit(0)
    else:
        # Old behavior: one Delaunay triangulation on all the points:
        zres = _QuadsAtRec1_( zXY[:,:,jr], vIDs, ztim[:,jr], zPnm, corigin, reskm, mode_ctl_vrtc,
                              lExitIfNone=True, idebug=idebug )
        if zres is None:
            return None
        xPxy1, vPids1, vTime1, xQpnts1, vQnam1 = zres
    del zres

    (nbP,_), (nbQ,_) = np.shape(xPxy1), np.shape(xQpnts1)
    print('\n *** At 1st record: '+str(nbQ)+' quadrangles out of '+str(nbP)+' points!\n')

    ##############
    # 2nd record #
    ##############
    jr = 1
    print('\n *** Quad recycling for jr=',jr)

    QUADS1 = Quadrangle( xPxy1, xQpnts1, vPids1, vTime1, vQnam1, date=cdats, origin=corigin, reskm_nmnl=reskm )

    # Recycling Quads found at 1st record (QUADS1):
    xPxy2, vTime2, xQpnts2, vPids2, vQnam2, vQIDs2  = RecycleQuads( zXY[:,:,jr], ztim[:,jr], vIDs, QUADS1,  iverbose=idebug )

    # `RecycleQuads()` may drop some quads (and points), so the numbers of quads and points must be updated here:
    (nbP,_), (nbQ,_) = np.shape(xPxy2), np.shape(xQpnts2)

    # Time to spot possible issues in these recycled quads at 2nd record and fix them...
    ifix = 0 ; # if ifix>0 later, then QUADS1 has to be rebuilt!

    # Fix #1: possible that some quads that were ok at the first record have become twisted (with a negative area) now
    # at the second record:
    nbQo,nbPo = nbQ,nbP
    zQcoor = np.array( [ xPxy2[xQpnts2[jQ,:],:] for jQ in range(nbQ) ])
    zareas = QuadsAreas( zQcoor )
    if np.any(zareas < 0.):
        print('WARNING: some quads have become twisted (negative area) in the second record (recycling)!')
        (idxFU,) = np.where(zareas < 0.)
        nFU = len(idxFU)
        print('       => '+str(nFU)+' of such quads...')
        print('       => calling `CancelQuadNegArea()` !')
        #
        xPxy2, vPids2, vTime2, xQpnts2, vQnam2, idxQk, idxPk = CancelQuadNegArea( xPxy2, vPids2, vTime2, xQpnts2, vQnam2 )
        #
        (nbP,_), (nbQ,_) = np.shape(xPxy2), np.shape(xQpnts2)
        if nbQo-nbQ != nFU:
            print('ERROR [QuadMesh2Rec()]: `nbQo-nbQ != nFU` (Areas) !'); exit(0)
        #
        print('    * '+str(nbQo-nbQ)+' quads in second records had to be supressed because of negative area!!!')
        print('       => cancelling the same quads at 1st record as well!')
        xPxy1, vPids1, vTime1, xQpnts1, vQnam1, _ = KeepSpcfdQuads( idxQk, xPxy1, vPids1, vTime1, xQpnts1, vQnam1 )
        ifix+=1
    #
    del zQcoor, zareas

    # Fix #2: here too, we must ensure that no quadrangle bears too much time inconsitency across vertices:
    if corigin == 'RGPS':
        nbQo,nbPo = nbQ,nbP
        # Check if time deviation accros the 4 vertices of a quadrangle is too large, and cancel it if so...
        xPxy2, vPids2, vTime2, xQpnts2, vQnam2, idxQk, idxPk = CancelQuadVrtcTDev( xPxy2, vPids2, vTime2, xQpnts2, vQnam2,
                                                                                    cfg.rc_t_dev_cancel, mode=mode_ctl_vrtc )
        (nbP,_), (nbQ,_) = np.shape(xPxy2), np.shape(xQpnts2)
        if nbQ<nbQo:
            print('    * '+str(nbQo-nbQ)+' quads in second records had to be supressed because of vertices time inconsistencies!!!')
            print('       => cancelling the same quads at 1st record as well!')
            xPxy1, vPids1, vTime1, xQpnts1, vQnam1, _ = KeepSpcfdQuads( idxQk, xPxy1, vPids1, vTime1, xQpnts1, vQnam1 )
            ifix+=1

    # Conversion to the `Quadrangle` class (+ we change IDs from triangle world [0:nT] to that of quad world [0:nQ]):
    if ifix>0:
        QUADS1 = Quadrangle( xPxy1, xQpnts1, vPids1, vTime1, vQnam1, date=cdats, origin=corigin, reskm_nmnl=reskm )
    QUADS2     = Quadrangle( xPxy2, xQpnts2, vPids2, vTime2, vQnam2, vQIDs=vQIDs2, date=cdats, origin=corigin, reskm_nmnl=reskm )

    if QUADS1.nP!=nbP or QUADS1.nQ!=nbQ or QUADS2.nP!=nbP or QUADS2.nQ!=nbQ:
        print('ERROR [QuadMesh2Rec()]: problem in the final number of quads and points!!!'); exit(0)
    print('\n *** Finally, we have '+str(nbQ)+' quadrangles out of '+str(nbP)+' points!\n')

    k1 = QuadStat( 0, QUADS1, resolkm=reskm, tolArea=cfg.rc_maxDevMeanAreaQuads )
    k2 = QuadStat( 1, QUADS2, resolkm=reskm, tolArea=cfg.rc_maxDevMeanAreaQuads )

    return QUADS1, QUADS2



def DeformationFromQuads( QUA1, QUA2, time_dev_max, quality_mode, lChckTimeRec2=True, idebug=0 ):
    '''
       Computes the deformation rates (divergence, maximum shear, total deformation) on the quadrangles
       followed between 2 records. This is the code of the `__main__` of `deformation.py`, moved here
       without any change in the logic (plots and the optional export of the quads for `sitrack` stay
       in the scripts), plus:
        * the time interval `dt` between the 2 records is also returned for each quad,
        * the option `lChckTimeRec2`.

       `config.initialize(mode)` and `config.updateConfig4Scale(reskm, mode)` must have been called by the
       caller before (they set all the `cfg.*` values used here).

       Input:
        * QUA1, QUA2:   `Quadrangle` objects at the 1st and 2nd record (from `QuadMesh2Rec()`)
        * time_dev_max: max time deviation of a point from the mean time of all the points of a record [s]
                        (before, given as argument of `deformation.py` by `do3ComputeDef_mp.sh`)
        * quality_mode: 'rgps', 'model', ... (deformations out of `[cfg.rc_MinDef,cfg.rc_MaxDef]` are
                        removed in the RGPS modes)
        * lChckTimeRec2: True  => (old behavior) the time check against `time_dev_max` is done at both records
                         False => only at the 1st record: needed with a wide window of accepted `dt` between
                                  the 2 positions of a buoy (like 64h-100h), where the 2nd-record times are spread
                                  on purpose (~72h and ~94h successors), and the check would stop the batch
       Returns:
        * a dictionary with the same content as the `npz/DEFORMATIONS_*.npz` file of `deformation.py`
          (keys: time, date, Npoints, Xc, Yc, X4, Y4, divergence, shear, total, quadArea, origin, reskm_nmnl),
          plus `dt`: (Npoints) time interval between the 2 records for each quad (mean over its 4 vertices) [s]
    '''
    from .     import config as cfg
    from .util import epoch2clock as e2c, CheckTimeConsistencyQuads

    nP1,nQ1 = QUA1.nP,QUA1.nQ
    print('        =>  '+str(nQ1)+' Quads constructed on '+str(nP1)+' points.')
    nP2,nQ2 = QUA2.nP,QUA2.nQ
    print('        =>  '+str(nQ2)+' Quads constructed on '+str(nP2)+' points.')

    # Have a look at the times of all points and get the actual mean time for each record:
    # (the time check that stops the batch is only done at the 2nd record if `lChckTimeRec2`)
    rTm1, rStD1 = CheckTimeConsistencyQuads(1, QUA1, time_dev_max, iverbose=idebug)
    if lChckTimeRec2:
        rTm2, rStD2 = CheckTimeConsistencyQuads(2, QUA2, time_dev_max, iverbose=idebug)
    else:
        rTm2 = np.mean(QUA2.PointTime) ; # same mean time as computed in `CheckTimeConsistencyQuads()`

    itimeC = int( 0.5*(rTm1+rTm2) )
    ctimeC = e2c(itimeC)
    print('\n *** Deformations will be calculated at about: '+ctimeC+'\n')
    rdt = rTm2 - rTm1

    reskm, reskm2 = QUA1.reskm_nmnl, QUA2.reskm_nmnl
    if reskm != reskm2:
        print('ERROR [DeformationFromQuads()]: quads do not have the same nominal resolution in the 2 records:',reskm, reskm2); exit(0)
    print('\n *** Nominal resolution for the Quads in both records =',reskm,'km')

    corigin = QUA1.origin

    print(' *** Min and max deformation allowed:',cfg.rc_MinDef, cfg.rc_MaxDef,' days^-1 !')
    if not cfg.lc_accurate_time:
        print(' *** Time step to be used: `dt` = '+str(round(rdt,2))+' = '+str(round(rdt/cfg.rc_day2sec,2))+' days')

    # The Quads we retain, i.e. those who exist in both records:
    vnm, idxK1, idxK2 = np.intersect1d( QUA1.QuadNames, QUA2.QuadNames, assume_unique=True, return_indices=True )

    if nQ1 == nQ2:
        print('\n *** Great! Both records have the same number of Quads!!!')
        nQ = nQ1
    else:
        print('\n [WARNING]: the 2 records do not have the same number of Quads!!!')
        nQ = len(vnm) ; # also = len(vidx*)
        znm, zidx1, zidx2 = np.intersect1d( QUA1.QuadIDs, QUA2.QuadIDs, assume_unique=True, return_indices=True )
        nQ2 = len(znm)
        if nQ!=nQ2 or np.sum(zidx1-idxK1)!=0 or np.sum(zidx2-idxK2)!=0:
            print('ERROR [DeformationFromQuads()]: we do not get the same info based on Quad names and Quad Ids !!!'); exit(0)
        #
    print('       => there are '+str(nQ)+' Quads common to the 2 records!\n')

    # Time of the 4 vertices of each quad at the 2 records, and time interval between the 2 records.
    # Times of a given buoy must not be the same in the 2 records:
    zTime1 = QUA1.MeshVrtcPntTime()[idxK1,:]
    zTime2 = QUA2.MeshVrtcPntTime()[idxK2,:]
    zdT = zTime2-zTime1
    if np.any(zdT==0.):
        print('ERROR [DeformationFromQuads()]: time for some buoys is the same in the 2 records!'); exit(0)
    # New: time interval between the 2 records for each quad (mean over its 4 vertices, which agree
    # within `cfg.rc_t_dev_cancel`) [s], so that the results can later be selected or compared by `dt`:
    zdtQ = np.mean( zdT, axis=1 )
    del zdT

    # Coordinates of the 4 points of quadrangles for the 2 consecutive records:
    zXY1 = QUA1.MeshPointXY[idxK1,:,:].copy() ; #  km !
    zXY2 = QUA2.MeshPointXY[idxK2,:,:].copy() ; #  km !

    # Computation of partial derivative of velocity vector constructed from the 2 consecutive positions:
    if cfg.lc_accurate_time:
        zX, zY, zU, zV, zdUdxy, zdVdxy, zAq = PDVfromPos( 1, zXY1, zXY2, QUA1.area()[idxK1], QUA2.area()[idxK2],
                                                          xtime1=zTime1, xtime2=zTime2, iverbose=idebug )
    else:
        zX, zY, zU, zV, zdUdxy, zdVdxy, zAq = PDVfromPos( rdt, zXY1, zXY2, QUA1.area()[idxK1], QUA2.area()[idxK2],
                                                          iverbose=idebug )
    del zXY1, zXY2, zTime1, zTime2, zU, zV
    # zX, zY => positions  of the 4 vertices at center of time interval!
    #   zAq  => Quad area used in the estimation of `zdUdxy, zdVdxy` !

    # Coordinates of barycenter of Quads at center of time interval:
    zXc = np.mean( zX[:,:], axis=1 )
    zYc = np.mean( zY[:,:], axis=1 )

    # Divergence aka SigmaI:
    zdiv = DivPDV(zdUdxy, zdVdxy)

    # `Maximum Shear Strain Rate`**2:
    zshr2 = Shear2PDV(zdUdxy, zdVdxy )
    del zdUdxy, zdVdxy

    (nD,) = np.shape(zdiv)
    if  nQ != nD:
        print('ERROR [DeformationFromQuads()]: `Q != nD` !!!'); exit(0)
    if  np.shape(zshr2) != (nD,):
        print('ERROR [DeformationFromQuads()]: `np.shape(zdiv) != np.shape(zshr2)` !!!'); exit(0)

    # Maximum Shear Strain Rate aka SigmaII:
    zshr = np.sqrt(zshr2)

    # Total deformation rate:
    ztot = np.zeros(nD)
    ztot[:] = np.sqrt( zdiv[:]*zdiv[:] + zshr2[:] )
    del zshr2

    # Non-realistic / error extreme values in computed deformation (RGPS modes only):
    if quality_mode in ['rgps','rgps_map','rgps_track']:
        ztotdm1 = ztot*cfg.rc_day2sec ; # same but in days^-1 !
        # Mind: `rc_MinDef` & `rc_MaxDef` are mode-dependant !
        lNeedClean = np.any( (ztotdm1 < cfg.rc_MinDef) | (ztotdm1 > cfg.rc_MaxDef) )
        if lNeedClean:
            (idxKeep,) = np.where( (ztotdm1 >= cfg.rc_MinDef) & (ztotdm1 <= cfg.rc_MaxDef) )
            nDn = len(idxKeep)
            if nDn < nD:
                print('\n *** EXCLUDING '+str(nD-nDn)+' deformation points (quads) because of excessively small deformation rate! (because mode='+quality_mode+')')
                zdiv = zdiv[idxKeep]
                zshr = zshr[idxKeep]
                ztot = ztot[idxKeep]
                zXc  =  zXc[idxKeep]
                zYc  =  zYc[idxKeep]
                zAq  =  zAq[idxKeep]
                zdtQ = zdtQ[idxKeep]
                nD   = nDn
                zX   = zX[idxKeep,:]
                zY   = zY[idxKeep,:]
        else:
            print('\n *** Great! No extreme deformation values were found!')
        del ztotdm1
        print('        =>  '+str(nD)+' Quads left.')

    # Same content as the `npz/DEFORMATIONS_*.npz` file of `deformation.py`, plus `dt`:
    return { 'time':itimeC, 'date':ctimeC, 'Npoints':nD, 'Xc':zXc, 'Yc':zYc, 'X4':zX, 'Y4':zY,
             'divergence':zdiv, 'shear':zshr, 'total':ztot, 'quadArea':zAq, 'origin':corigin,
             'reskm_nmnl':reskm, 'dt':zdtQ }



def lIntersect2Quads( pQxy1, pQxy2 ):
    '''
       (Moved from `gatherSlctBatch.py`, unchanged)
       * pQxy1: cartesian coordinates of a quad, shape = (4,2)
       * pQxy2: cartesian coordinates of another quad, shape = (4,2)

       => will return true if the 2 quads intersect each other, and the area of their intersection
    '''
    from shapely.geometry import Polygon
    #
    (n4,n2) = np.shape(pQxy1)
    if n4!=4 or n2!=2:
        print('ERROR [lIntersect2Quads()]: wrong shape for `pQxy1` !'); exit(0)
    if np.shape(pQxy2) != (n4,n2):
        print('ERROR [lIntersect2Quads()]: wrong shape for `pQxy2` !'); exit(0)
    #
    zP1 = Polygon( [ (pQxy1[i,0],pQxy1[i,1]) for i in range(4) ] )
    zP2 = Polygon( [ (pQxy2[i,0],pQxy2[i,1]) for i in range(4) ] )
    #
    return zP1.intersects(zP2), zP1.intersection(zP2).area



def lOverlapAnyOtherQuad( pQxy, pQA, pMQxy, pMQA, frac_overlap=0.1, iverbose=0 ):
    '''
       (Moved from `gatherSlctBatch.py`, unchanged, except the unused argument `scale` that is removed)
       * pQxy:  cartesian coordinates of 1 quad, shape = (4,2)
       * pQA:   area of this quad (km^2)
       * pMQxy: cartesian coordinates of a group of quads, shape = (nq,4,2)
       * pMQA:  area of a group of quads, shape = (nq) (km^2)

       => will return true if the quad `pQxy` overlaps partially (or completely) at least 1 quad of `pMQxy` !
          ==> to be considered an overlap, the intersection area of the 2 quads must be
              > frac_overlap * (the largest of the 2 areas)
    '''
    (n4,n2) = np.shape(pQxy)
    if n4!=4 or n2!=2:
        print('ERROR [lOverlapAnyOtherQuad()]: wrong shape for `pQxy` !'); exit(0)
    (nq,n4,n2) = np.shape(pMQxy)
    if n4!=4 or n2!=2:
        print('ERROR [lOverlapAnyOtherQuad()]: wrong shape for `pMQxy` !'); exit(0)
    (iq,) = np.shape(pMQA)
    if iq!=nq:
        print('ERROR [lOverlapAnyOtherQuad()]: wrong shape for `pMQA` !'); exit(0)

    if iverbose>0: print(' *** [lOverlapAnyOtherQuad()]: we have',nq,'quads to test against...')
    #
    lovrlp = False
    for jq in range(nq):
        li, zAi = lIntersect2Quads( pQxy, pMQxy[jq,:,:] )
        if li:
            znmnl_area = max( pQA, pMQA[jq] )
            if zAi<0.:
                print('ERROR [lOverlapAnyOtherQuad()]: negative intersection area!'); exit(0)
            if zAi/znmnl_area > frac_overlap:
                lovrlp = True
                break
    #
    return lovrlp



def SelectNonOverlapQuads( pDefs, reskm ):
    '''
       For one batch, puts together the deformations obtained with several sub-sampling radii `rd_ss`
       (several "realisations" of the coarsening): keeps all the quads of the realisation that has the most
       quads (the "winner"), then adds the quads of the other realisations that do not overlap too much
       (`cfg.rcFracOverlapOK`) any quad already kept. This is the code of the `__main__` of
       `gatherSlctBatch.py`, moved here without any change in the logic (plots stay in the scripts),
       working on the dictionaries returned by `DeformationFromQuads()` instead of the `DEFORMATIONS_*.npz` files.

       `config.updateConfig4Scale(reskm, ...)` must have been called by the caller before (`cfg.rcFracOverlapOK`).

       Input:
        * pDefs: list of `(rd_ss, dDef)`, `dDef` being the dictionary returned by `DeformationFromQuads()`
                 for this batch with the sub-sampling radius `rd_ss` [km]
        * reskm: nominal scale [km]
       Returns:
        * a dictionary with the same keys as `DeformationFromQuads()` (so same content as the old
          `DEFORMATIONS_*_SLCT<reskm>km.npz` file, plus `dt`), or `None` if `pDefs` is empty
    '''
    from . import config as cfg

    nbF = len(pDefs)
    if nbF==0:
        return None
    print('\n *** IMPORTANT: `rcFracOverlapOK` to be used for '+str(reskm)+':', cfg.rcFracOverlapOK, '\n')

    # Realisations sorted by `rd_ss` (as numbers). Before (old `gatherSlctBatch.py`), they were sorted on the
    # file names as strings ("10-..." before "5.5-...") and `rd_ss` was cut to an integer (5.5 => 5), which
    # also changed the choice of the winner when 2 realisations have the same number of quads:
    zord = np.argsort( [ float(rdss) for (rdss,_) in pDefs ], kind='stable' )
    vsubRes = np.array( [ float(pDefs[i][0]) for i in zord ] ) ; # coarsifying resolution [km]
    lDefs   = [ pDefs[i][1] for i in zord ]

    # Number of deformation quadrangles of each realisation:
    kNbPoints = np.array( [ int(dd['Npoints']) for dd in lDefs ], dtype=int )
    for kf in range(nbF):
        print('\n  # Realisation '+str(vsubRes[kf])+'km => '+str(kNbPoints[kf])+' deformation quads!')

    # Indices of realisations we keep at the end, and for each of them the indices of quads to retain:
    idxF2K   = []
    idxF_Q2K = []

    # Winner: the realisation with the most quads; if several, the one with `rd_ss` closest to the default one:
    kw = np.argmax(kNbPoints)
    Nmax = kNbPoints[kw]
    (idxmax,) = np.where(kNbPoints==Nmax)
    nn = len(idxmax)
    if nn>1:
        # Default `rd_ss` of the current scale, set by `config.updateConfig4Scale()` for any scale. Before, it was
        # looked up in the list `cfg.rcV_sckm` (10, 20, 40, ... km): for any other scale nothing was found and
        # this line crashed (NumPy shape error):
        zdss = cfg.rc_d_ss
        ki = np.argmin( np.abs(vsubRes[idxmax] - zdss ) )
        kw = idxmax[ki]
    Nmax = kNbPoints[kw]
    print(' *** Winner is at index:',kw,'(',Nmax,'points),',vsubRes[kw],'km,',nn,'realisations with this number of points.')
    #
    idxF2K.append(kw)
    idxF_Q2K.append( np.arange(Nmax, dtype=int) )

    # The "in use" quads coordinates array:
    nQmaxF = nbF*Nmax ; # the ever max number of gathered quads we can expect
    zInUseXY = np.zeros((nQmaxF,4,2)) - 9999.
    zInUseAa = np.zeros((nQmaxF))     - 9999. ; # Area of quad in km
    zmsk     = np.zeros( nQmaxF , dtype='i1' )

    # 1/ Keep all the quads of the winner:
    zInUseXY[0:Nmax,:,0], zInUseXY[0:Nmax,:,1] = lDefs[kw]['X4'], lDefs[kw]['Y4']
    zInUseAa[0:Nmax] = lDefs[kw]['quadArea']
    zmsk[0:Nmax] = 1
    knxt = Nmax

    # 2/ Add the quads of the other realisations that do not overlap too much the quads already kept.
    # The realisations with the most quads come first (same rule as for the winner), as the quads added first
    # take the space; if 2 have the same number of quads, the smallest `rd_ss` first. Before (old
    # `gatherSlctBatch.py`) the order was that of the file names sorted as strings, without any reason:
    vorder = np.argsort( -kNbPoints, kind='stable' )
    for kf in vorder:
        if kf != kw:
            zX4, zY4 = lDefs[kf]['X4'], lDefs[kf]['Y4']
            zAa = lDefs[kf]['quadArea']
            (nQ,_) = np.shape(zX4)
            print('\n *** Realisation '+str(vsubRes[kf])+'km: ',nQ,'quads...')
            icpt = 0
            idxQ2K = []
            for jQ in range(nQ):
                zQxy = np.array([zX4[jQ,:],zY4[jQ,:]]).T ; # shape = (4,2)  (1 quad => x,y coordinates for 4 points)
                zQAa =           zAa[jQ]
                if not lOverlapAnyOtherQuad( zQxy, zQAa, zInUseXY[:knxt,:,:], zInUseAa[:knxt],
                                             frac_overlap=cfg.rcFracOverlapOK ):
                    # Store the coordinates AND the area of the newly selected quad, so that the next quads are
                    # tested against it with the largest of the 2 areas, as intended. Before (old `gatherSlctBatch.py`),
                    # its area stayed at -9999, so the test used the area of the tested quad only (a small quad next
                    # to a larger selected one was rejected too easily):
                    zInUseXY[knxt,:,:] = zQxy[:,:]
                    zInUseAa[knxt]     = zQAa
                    zmsk[knxt] = 1
                    if icpt==0:
                        idxF2K.append(kf) ; # at least 1 quad selected, we keep this realisation!
                    idxQ2K.append(jQ)
                    icpt += 1
                    knxt += 1
            idxQ2K = np.array(idxQ2K, dtype=int)
            if len(idxQ2K)>0:
                print('     => '+str(len(idxQ2K))+' quads selected!' )
                idxF_Q2K.append( idxQ2K )

    nQtot = np.sum(zmsk)
    print('\n\n   ### SUMMARY ###\n    At the end we selected '+str(nQtot)+' quads!')
    qcpt = 0
    for jf in range(len(idxF2K)):
        print('    - realisation '+str(vsubRes[idxF2K[jf]])+'km => '+str(len(idxF_Q2K[jf]))+' quads kept')
        qcpt += len(idxF_Q2K[jf])
    if qcpt != nQtot:
        print('ERROR [SelectNonOverlapQuads()]: something went wrong! `qcpt != nQtot`'); exit(0)

    # Put together the retained quads of the retained realisations (in this order):
    dOut = { 'Npoints':nQtot, 'origin':lDefs[kw]['origin'], 'reskm_nmnl':lDefs[kw]['reskm_nmnl'] }
    for ck in ['Xc','Yc','X4','Y4','divergence','shear','total','quadArea','dt']:
        dOut[ck] = np.concatenate( [ lDefs[idxF2K[jf]][ck][idxF_Q2K[jf]] for jf in range(len(idxF2K)) ], axis=0 )
    # Date from the first retained realisation (the winner), as in the old script:
    dOut['time'], dOut['date'] = lDefs[kw]['time'], lDefs[kw]['date']
    return dOut
