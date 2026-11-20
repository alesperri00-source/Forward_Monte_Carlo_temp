//
// Created by Joris on 11/07/2018.
//
#ifndef INVERSE_3D_NEW_ENERGY_CHANGES_H
#define INVERSE_3D_NEW_ENERGY_CHANGES_H
#endif //INVERSE_3D_NEW_ENERGY_CHANGES_H

#include <iostream>
#include <Eigen/Dense>
#include <vector>
#include "Functions.h"
#include "Initialize.h"
#include "global.h"
using namespace Eigen;

// Energy change of a move. Two-body part: sum of Interaction_E over the monomers at the new sites minus those at the
// old sites, in the same order as before, so that with lambda3 = 0 the result is identical to the original code.
// Three-body part: a moved physical bead p forms C(m_new, 2) triples with the m_new beads at its new site and breaks
// C(m_old, 2) with the m_old beads it leaves behind. Only one monomer of the pair moved by a crankshaft can be a bead
// (beads are 4 monomers apart), so the other moved monomer never changes these counts.
double delta_E_crankshaft(int pol_length, std::vector<Vector3i> &polymer, int site, Vector3i prop_move1, Vector3i prop_move2,int thread_num){
    const int p1 = (site+1)%pol_length, p2 = (site+2)%pol_length;
    double energy_change = 0;
    int beads_new1 = 0, beads_new2 = 0, beads_old1 = 0, beads_old2 = 0;
    if (locations[thread_num].find({prop_move1[0],prop_move1[1],prop_move1[2]})!=locations[thread_num].end()){
        for (auto elem : locations[thread_num].find({prop_move1[0],prop_move1[1],prop_move1[2]})->second ) {
            energy_change += Interaction_E[elem][p1];
            beads_new1 += is_bead(elem);
        }
    }
    if (locations[thread_num].find({prop_move2[0],prop_move2[1],prop_move2[2]})!=locations[thread_num].end()){
        for (auto elem : locations[thread_num].find({prop_move2[0],prop_move2[1],prop_move2[2]})->second ) {
            energy_change += Interaction_E[elem][p2];
            beads_new2 += is_bead(elem);
        }
    }
    for (auto elem : locations[thread_num].find({polymer[p1][0],polymer[p1][1],polymer[p1][2]})->second ) {
        if (elem != p1){
            energy_change -= Interaction_E[p1][elem];
            beads_old1 += is_bead(elem);
        }
    }
    for (auto elem : locations[thread_num].find({polymer[p2][0],polymer[p2][1],polymer[p2][2]})->second ) {
        if (elem != p2){
            energy_change -= Interaction_E[p2][elem];
            beads_old2 += is_bead(elem);
        }
    }
    if (lambda3 != 0) {
        if (is_bead(p1)) energy_change += lambda3 * (bead_pairs(beads_new1) - bead_pairs(beads_old1));
        if (is_bead(p2)) energy_change += lambda3 * (bead_pairs(beads_new2) - bead_pairs(beads_old2));
    }
    return energy_change;
}

// double delta_E_other(std::vector<Vector3i> &polymer, int site, int pol_length, Vector3i prop_move1,int thread_num){
//     double energy_change = 0;
//     if (locations[thread_num].find({prop_move1[0],prop_move1[1],prop_move1[2]})!=locations[thread_num].end()){
//         for (auto elem : locations[thread_num].find({prop_move1[0],prop_move1[1],prop_move1[2]})->second ) {
//             energy_change += Interaction_E[elem][(site+1)%pol_length];
//         }
//     }
//     for (auto elem : locations[thread_num].find({polymer[(site+1)%pol_length][0],polymer[(site+1)%pol_length][1],polymer[(site+1)%pol_length][2]})->second ) {
//         if (elem != (site+1)%pol_length){
//             energy_change -= Interaction_E[(site+1)%pol_length][elem];
//         }
//     }
//     return energy_change;
//}

// Kink and loop moves: monomer p = site + 1 moves to prop_move1. Same as the original above, plus the 3-body change.
double delta_E_other(std::vector<Vector3i> &polymer, int site, int pol_length, Vector3i prop_move1,int thread_num){
    const int p = (site+1)%pol_length;
    double energy_change = 0;
    int beads_new = 0, beads_old = 0;  // beads at the new site; beads at the old site other than p
    if (locations[thread_num].find({prop_move1[0],prop_move1[1],prop_move1[2]})!=locations[thread_num].end()){
        for (auto elem : locations[thread_num].find({prop_move1[0],prop_move1[1],prop_move1[2]})->second ) {
            energy_change += Interaction_E[elem][p];
            beads_new += is_bead(elem);
        }
    }
    for (auto elem : locations[thread_num].find({polymer[p][0],polymer[p][1],polymer[p][2]})->second ) {
        if (elem != p){
            energy_change -= Interaction_E[p][elem];
            beads_old += is_bead(elem);
        }
    }
    if (lambda3 != 0 && is_bead(p)) energy_change += lambda3 * (bead_pairs(beads_new) - bead_pairs(beads_old));
    return energy_change;
}
