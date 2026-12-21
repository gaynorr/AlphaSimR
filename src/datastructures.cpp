/**
Copyright Gary K. Chen (gchen98@gmail.com)

This file is part of the Markovian Coalescent Simulator (MaCS),
<https://github.com/gchen98/macs>. It has been modified by the AlphaSimR
authors for use in AlphaSimR. The file LICENSE.note, in the root of the
AlphaSimR sources, describes those modifications.

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

    http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.
**/
#include <Rcpp.h>
#include <iostream>
#include <sstream>
#include "simulator.h"

using namespace std;

ChrPosition::ChrPosition(unsigned long int iGraphIteration,
                         double position){
  this->iGraphIteration = iGraphIteration;
  this->position = position;
}

PtrRefCountable::PtrRefCountable(){
  references = 0;
}

PtrRefCountable::~PtrRefCountable(){
  //    cout<<"Parent destructor\n";
}

Mutation::Mutation(double dLocation,double dFreq){
  this->dLocation = dLocation;
  this->dFreq = dFreq;
  this->bPrintOutput = false;
}

Mutation::~Mutation(){
  //    cout<<"Mutation destructor\n";
}

GeneConversion::GeneConversion(double dEndPos):
  PtrRefCountable(){
  this ->dEndPos = dEndPos;
}

GeneConversion::~GeneConversion(){
}

HotSpotBin::HotSpotBin(double dStart,
                       double dEnd,double dRate){
  this->dStart = dStart;
  this->dEnd = dEnd;
  this->dRate = dRate;
}

AlleleFreqBin::AlleleFreqBin(double dStart,
                             double dEnd, double dFreq){
  this->dStart = dStart;
  this->dEnd = dEnd;
  this->dFreq = dFreq;
  this->iObservedCounts = 0;
}

AlleleFreqBin::~AlleleFreqBin(){
}


Population::Population(){
  setChrSampled(0);
  setPopSize(1);
  dGrowthAlpha=0;
  dLastTime=0;
}


void Population::setLastTime(double time){
  this->dLastTime = time;
}

double Population::getLastTime(){
  return this->dLastTime;
}

void Population::setGrowthAlpha(double alpha){
  this->dGrowthAlpha = alpha;
}

double Population::getGrowthAlpha(){
  return this->dGrowthAlpha;
}

void Population::setChrSampled(int iChrSampled){
  this->iChrSampled = iChrSampled;
}

void Population::setPopSize(double dPopSize){
  this->dPopSize = dPopSize;
}

Edge::Edge(NodePtr & topNode,NodePtr & bottomNode):
  PtrRefCountable(){
  this->dLength = topNode->getHeight() - bottomNode->getHeight();
  this->topNode = topNode;
  this->getBottomNodeRef() = bottomNode;
  this->bDeleted = false;
  this->bInQueue = false;
  this->bInCurrentTree = false;
  this->iGraphIteration = 0;
  this->iVectorIndex = -1;
  this->iVectorPop = 0;
}

Edge::~Edge(){
}

void Edge::setBottomNode(NodePtr & bottomNode){
  this->dLength = topNode->getHeight() - bottomNode->getHeight();
  this->bottomNode = bottomNode;
}

const char* Node::getTypeStr(){
  switch(iType){
  case COAL:
    return "coal";
  case XOVER:
    return "xover";
  case MIGRATION:
    return "migr";
  case SAMPLE:
    return "sampl";
  case QUERY:
    return "query";
  }
  return "undef";
}

void Node::addNewEdge(EdgeLocation iLocation,
                      EdgePtr & newEdge){
  switch (iLocation){
  case Node::TOP_EDGE:
    if (topEdgeSize) this->topEdge2 = newEdge;
    else this->topEdge1 = newEdge;
    ++topEdgeSize;
    break;
  case Node::BOTTOM_EDGE:
    if (bottomEdgeSize) this->bottomEdge2 = newEdge;
    else this->bottomEdge1 = newEdge;
    ++bottomEdgeSize;
    break;
    break;
  }
}

void Node::replaceOldWithNewEdge(EdgeLocation iLocation,
                                 EdgePtr & oldEdge,EdgePtr & newEdge){
  bool found = false;
  unsigned int i=0;
  if (iLocation==Node::TOP_EDGE){
    while(!found && i<this->topEdgeSize){
      WeakEdgePtr & topEdge = i?topEdge2:topEdge1;
      if (topEdge.lock()==oldEdge){
        topEdge=WeakEdgePtr(newEdge);
        found = true;
      }else{
        ++i;
      }
    }
  }else if (iLocation==Node::BOTTOM_EDGE){
    while(!found && i<this->bottomEdgeSize){
      WeakEdgePtr & bottomEdge = i?bottomEdge2:bottomEdge1;
      if (bottomEdge.lock()==oldEdge){
        bottomEdge = WeakEdgePtr(newEdge);
        found = true;
      }else{
        ++i;
      }
    }
    if (!found) throw "Can't find bottom edge in replace edge";
  }
}

// Monotonic node ids make ordering deterministic (can work across threads).
// std::atomic<unsigned long long> Node::sNextId(0);
// Thread-local node ids make ordering deterministic (only within a thread).
thread_local unsigned long long Node::sNextId = 0;
// thread_local will not work across OpenMP threads, but we don't need that,
// in fact it will slow OpenMP parallelization!

Node::Node(NodeType iType,short int iPopulation,double dHeight):
  PtrRefCountable(){
  // Assign a stable id so NodePtrSet ordering is reproducible (can work across threads).
  // this->iNodeId = sNextId.fetch_add(1, std::memory_order_relaxed);
  // Assign a stable id so NodePtrSet ordering is reproducible (only within a thread).
  this->iNodeId = sNextId++;
  // sNextId++ will not work across OpenMP threads, but we don't need that,
  // in fact it will slow OpenMP parallelization!
  this->iType = iType;
  this->iPopulation = iPopulation;
  this->dHeight = dHeight;
  this->bEventDefined = false;
  this->topEdgeSize=0;
  this->bottomEdgeSize=0;
  this->bDeleted = false;
}

Node::~Node(){
}

SampleNode::SampleNode(short int iPopulation,int iId):
  Node(Node::SAMPLE,iPopulation,0.0){
  this->bAffected = false;
  this->iId = iId;
}


Event::~Event(){
}

Event::Event(EventType iType,double dTime):
  PtrRefCountable(){
  this->iType = iType;
  this->dTime = dTime;
  this->bMarkedForDelete = false;
  if (dTime>Node::MAX_HEIGHT) throw "Stop here\n";
}



GenericEvent::GenericEvent(EventType iType,double dTime,
                           double dParameterValue):
  Event(iType,dTime){
  this->dParameterValue = dParameterValue;
  //macsMessages()<<"destroying generic event at height "<<dTime<<endl;
}

double GenericEvent::getParamValue(){
  return this->dParameterValue;
}

MigrationEvent::MigrationEvent(EventType iType,double dTime,
                               short int iPopMigratedTo,short int iPopMigratedFrom):
  Event(iType,dTime){
  this->iPopMigratedTo = iPopMigratedTo;
  this->iPopMigratedFrom = iPopMigratedFrom;
}

MigrationRateEvent::MigrationRateEvent(EventType iType,
                                       double dTime,short int iSourcePop,short int iDestPop,
                                       double dRate):
  Event(iType,dTime){
  this->iSourcePop=iSourcePop;
  this->iDestPop=iDestPop;
  this->dRate=dRate;
}

short int MigrationRateEvent::getSourcePop(){
  return this->iSourcePop;
}

short int MigrationRateEvent::getDestPop(){
  return this->iDestPop;
}

double MigrationRateEvent::getRate(){
  return this->dRate;
}

MigrationRateMatrixEvent::MigrationRateMatrixEvent(
  EventType iType,double dTime,MatrixDouble dMigrationMatrix):
  Event(iType,dTime){
  this->dMigrationMatrix = dMigrationMatrix;
}

MatrixDouble MigrationRateMatrixEvent::getMigrationMatrix(){
  return this->dMigrationMatrix;
}

CoalEvent::CoalEvent(EventType iType,double dTime,
                     short int iPopulation):
  Event(iType,dTime){
  this->iPopulation = iPopulation;
}


XoverEvent::XoverEvent(EventType iType,double dTime,
                       short int iPopulation):Event(iType,dTime){
  this->iPopulation = iPopulation;
}

PopSizeChangeEvent::PopSizeChangeEvent(EventType iType,double dTime,
                                       short int iPopulationIndex,double dPopChangeParam):
  Event(iType,dTime){
  
  this->iPopulationIndex=iPopulationIndex;
  this->dPopChangeParam=dPopChangeParam;
}

short int PopSizeChangeEvent::getPopulationIndex(){
  return iPopulationIndex;
}

double PopSizeChangeEvent::getPopChangeParam(){
  return dPopChangeParam;
}


PopJoinEvent::PopJoinEvent(EventType iType,double dTime,
                           short int iSourcePop,short int iDestPop):
  Event(iType,dTime){
  this->iSourcePop = iSourcePop;
  this->iDestPop = iDestPop;
}

short int PopJoinEvent::getSourcePop(){
  return iSourcePop;
}

short int PopJoinEvent::getDestPop(){
  return iDestPop;
}

GraphBuilder::~GraphBuilder(){
  this->pConfig = NULL;
  this->pRandNumGenerator = NULL;
  
  delete this->pEdgeListInARG;
  delete this->pEdgeVectorByPop;
  
  delete this->pVectorIndicesToRecycle;
  delete [] pTreeEdgesToCoalesceArray;
  delete this->pEdgeVectorInTree;
  delete [] this->pSampleNodeArray;
  MutationPtrVector::iterator it;
  for(it=pMutationPtrVector->begin();it!=pMutationPtrVector->end();++it){
    delete(*it);
  }
  delete this->pMutationPtrVector;
  delete this->pEventList;
  // Tracts still open at the end of the chromosome are left in the set,
  // which holds plain pointers and so does not free them
  GeneConversionPtrSet::iterator itGC;
  for(itGC=pGeneConversionPtrSet->begin();itGC!=pGeneConversionPtrSet->end();++itGC){
    delete(*itGC);
  }
  delete this->pGeneConversionPtrSet;
  delete [] sites;
  delete pChrPositionQueue;
}

GraphBuilder::GraphBuilder(Configuration *pConfig,RandNumGenerator * pRG){
  this->iGraphIteration = 0;
  this->bIncrementHistory = false;
  this->iTotalTreeEdges = 0;
  this->dLastTreeLength = 0.;
  this->iSitesSeen = 0;
  // Ascertainment needs the allele frequency of every site, so it cannot be
  // combined with the reservoir
  this->bReservoir = (pConfig->iMaxSites>0) && !pConfig->bSNPAscertainment;
  if (this->bReservoir){
    this->mutations.reserve(pConfig->iMaxSites);
  }
  this->pConfig = pConfig;
  this->pChrPositionQueue = new ChrPositionQueue;
  this->dTrailingGap = pConfig->dBasesToTrack/pConfig->dSeqLength;
  this->bEndGeneConversion = false;
  this->bBeginGeneConversion = false;
  this->dScaledRecombRate = pConfig->dRecombRateRAcrossSites*
    (pConfig->dGeneConvRatio+1.);
  this->dMigrationMatrix = pConfig->dMigrationMatrix;
  this->pRandNumGenerator = pRG;
  this->pEdgeVectorByPop = new EdgePtrVectorByPop;
  this->pVectorIndicesToRecycle = new EdgeIndexQueueByPop;
  this->pEdgeListInARG = new EdgePtrList;
  this->pTreeEdgesToCoalesceArray = new EdgePtr[pConfig->iSampleSize];
  for (int i=0;i<pConfig->iTotalPops;++i){
    this->pEdgeVectorByPop->push_back(EdgePtrVector());
    this->pVectorIndicesToRecycle->push_back(EdgeIndexQueue());
  }
  this->pSampleNodeArray = new NodePtr[pConfig->iSampleSize];
  sites = new bool[pConfig->iSampleSize];
  this->pEdgeVectorInTree = new EdgePtrVector;
  this->pMutationPtrVector = new MutationPtrVector;
  this->pEventList = new EventPtrList;
  EventPtrList::iterator it = pConfig->pEventList->begin();
  for (it=pConfig->pEventList->begin();it!=pConfig->pEventList->end();++it){
    this->pEventList->push_back(*it);
  }
  this->pGeneConversionPtrSet = new GeneConversionPtrSet;
  if (pConfig->pAlleleFreqBinPtrSet!=NULL){
    AlleleFreqBinPtrSet::iterator it2;
    for (it2=pConfig->pAlleleFreqBinPtrSet->begin();it2!=pConfig->pAlleleFreqBinPtrSet->end();++it2){
      AlleleFreqBinPtr ptr = *it2;
      ptr->iObservedCounts = 0;
    }
  }
}

void GraphBuilder::checkPopCountIntegrity(PopVector & pPopList,
                                          double dTime){
  int iTotalPops = pPopList.size();
  vector<int> iCounts;
  vector <vector <int> > edgeIndices;
  for (int k=0;k<iTotalPops;++k){
    vector<int> temp;
    edgeIndices.push_back(temp);
    iCounts.push_back(0);    }
  for (int k=0;k<iTotalPops;++k){
    EdgePtrVector & pEdgeVector = this->pEdgeVectorByPop->at(k);
    for (unsigned int i=0;i<pEdgeVector.size();++i){
      if (!pEdgeVector[i]->bDeleted && pEdgeVector[i]
            ->getBottomNodeRef()->getHeight()<=dTime &&
              pEdgeVector[i]->getTopNodeRef()->getHeight()>dTime){
        int iPopulation = pEdgeVector[i]->getBottomNodeRef()->getPopulation();
        ++iCounts[iPopulation];
        edgeIndices[iPopulation].push_back(i);
      }
    }
    if (coalescingEdge->getBottomNodeRef()->getPopulation()==k &&
        coalescingEdge->getBottomNodeRef()->getHeight()<=dTime &&
        coalescingEdge->getTopNodeRef()->getHeight()>dTime){
      ++iCounts[k];
    }
    if (originExtension->getBottomNodeRef()->getPopulation()==k &&
        originExtension->getBottomNodeRef()->getHeight()<=dTime &&
        originExtension->getTopNodeRef()->getHeight()>dTime){
      ++iCounts[k];
    }
  }
  
  for (int j=0;j<iTotalPops;++j){
    if (pPopList[j].getChrSampled()!=iCounts[j]){
      macsMessages()<<"At time: "<<dTime<<endl;
      macsMessages()<<"pop:"<<j<<",size:"<<pPopList[j].getChrSampled()<<endl;
      macsMessages()<<"pop:"<<j<<",found:"<<iCounts[j]<<endl;
      printDataStructures();
      throw "Mismatch in pop counts in CheckPopCountIntegrity" ;
    }
  }
}

void GraphBuilder::insertNodeInRunningEdge(NodePtr & newNode,EdgePtr & tempEdge){
  
  NodePtr & bottomNode = tempEdge->getBottomNodeRef();
  NodePtr & topNode = tempEdge->getTopNodeRef();
  
  EdgePtr tempEdgeCopy = tempEdge;
  
  tempEdge = EdgePtr(new Edge(topNode,newNode));
  tempEdge->iGraphIteration = iGraphIteration;
  newNode->addNewEdge(Node::TOP_EDGE,tempEdge);
  tempEdge->getTopNodeRef()->replaceOldWithNewEdge(
      Node::BOTTOM_EDGE,tempEdgeCopy,tempEdge);
  
  EdgePtr newBottomEdge = EdgePtr(new Edge(newNode,bottomNode));
  newBottomEdge->iGraphIteration = iGraphIteration;
  newNode->addNewEdge(Node::BOTTOM_EDGE,newBottomEdge);
  addEdge(newBottomEdge);
  bottomNode->replaceOldWithNewEdge(Node::TOP_EDGE,tempEdgeCopy,
                                    newBottomEdge);
}


void GraphBuilder::mergeEdges(EdgePtr & topEdge,EdgePtr & bottomEdge){
  // mark expired node as deleted
  bottomEdge->getTopNodeRef()->bDeleted = true;
  NodePtr & bottomNode = bottomEdge->getBottomNodeRef();
  bottomNode->replaceOldWithNewEdge(Node::TOP_EDGE,bottomEdge,topEdge);
  topEdge->setBottomNode(bottomNode);
  deleteEdge(bottomEdge);
}

void GraphBuilder::insertNodeInEdge(NodePtr & newNode,
                                    EdgePtr & selectedEdge){
  
  NodePtr bottomNodeCopy = selectedEdge->getBottomNodeRef();
  int iGraphIteration = selectedEdge->iGraphIteration;
  selectedEdge->setBottomNode(newNode);
  newNode->addNewEdge(Node::TOP_EDGE,selectedEdge);
  EdgePtr newBottomEdge = EdgePtr(new Edge(newNode,bottomNodeCopy));
  newBottomEdge->iGraphIteration = iGraphIteration;
  addEdge(newBottomEdge);
  bottomNodeCopy->replaceOldWithNewEdge(Node::TOP_EDGE,selectedEdge,
                                        newBottomEdge);
  newNode->addNewEdge(Node::BOTTOM_EDGE,newBottomEdge);
}



void GraphBuilder::deleteEdge(EdgePtr & edge){
  if (!edge->bDeleted){
    edge->bDeleted = true;
    // Hand the vector slot back straight away. It used to be recycled only
    // when getRandomEdgeToCoalesce happened to draw it, so the vector filled
    // up with deleted edges and the rejection sampler paid to skip them.
    if (edge->iVectorIndex>=0 && !edge->bInQueue){
      EdgeIndexQueue & queue = this->pVectorIndicesToRecycle->
        at(edge->iVectorPop);
      queue.push(edge->iVectorIndex);
      edge->bInQueue = true;
    }
  }
}

// Insert into EdgeVector, pop refers to bottom node
void GraphBuilder::addEdge(EdgePtr & edge){
  unsigned int iPopulation = edge->getBottomNodeRef()->getPopulation();
  this->pEdgeListInARG->push_back(edge);
  while (iPopulation>=pEdgeVectorByPop->size()){
    this->pEdgeVectorByPop->push_back(EdgePtrVector());
    this->pVectorIndicesToRecycle->push_back(EdgeIndexQueue());
  }
  if (iPopulation>=pEdgeVectorByPop->size()){
    throw "Something wrong with while loop";
  }
  
  // Insert into the vector allowing for random access
  EdgePtrVector & pEdgeVector = this->pEdgeVectorByPop->
    at(iPopulation);
  EdgeIndexQueue & pVectorIndicesToRecycle = this->pVectorIndicesToRecycle->
    at(iPopulation);
  if (pVectorIndicesToRecycle.empty()){
    edge->iVectorIndex = static_cast<int>(pEdgeVector.size());
    pEdgeVector.push_back(edge);
  }else{
    int iIndex = pVectorIndicesToRecycle.front();
    pVectorIndicesToRecycle.pop();
    // The edge being evicted no longer owns this slot
    if (pEdgeVector[iIndex]!=NULL){
      pEdgeVector[iIndex]->iVectorIndex = -1;
    }
    edge->iVectorIndex = iIndex;
    pEdgeVector[iIndex] = edge;
  }
  edge->iVectorPop = iPopulation;
  edge->bInQueue = false;
}

void GraphBuilder::addEdgeToCurrentTree(EdgePtr & edge){
  edge->bInCurrentTree = true;
  edge->iGraphIteration = this->iGraphIteration;
  if (iTotalTreeEdges<pEdgeVectorInTree->size()){
    pEdgeVectorInTree->at(iTotalTreeEdges) = edge;
  }else{
    pEdgeVectorInTree->push_back(edge);
  }
  ++iTotalTreeEdges;
}


void GraphBuilder::buildTreeIndex(){
  // Walks the current tree once, recording a running total of the length of
  // its live edges, and clears the in-tree flag as it goes. The running
  // totals are what getRandomEdgeOnTree searches, and their final value is
  // the total tree length, so both are produced by this single pass.
  treePrefixSum.clear();
  treePrefixIdx.clear();
  double dRunningLength = 0.0;
  for (unsigned int i=0;i<iTotalTreeEdges;++i){
    EdgePtr & curEdge = pEdgeVectorInTree->at(i);
    // The flag is cleared for every edge this pass sees, deleted or not.
    // Clearing it only for live edges leaves a deleted edge marked as
    // already in the tree, and markEdgesAbove reads that flag as a signal
    // to stop climbing.
    curEdge->bInCurrentTree = false;
    if (!curEdge->bDeleted){
      dRunningLength+=curEdge->getLength();
      treePrefixSum.push_back(dRunningLength);
      treePrefixIdx.push_back(i);
    }
  }
  dLastTreeLength = dRunningLength;
}

void GraphBuilder::initializeCurrentTree(){
  // this method does two things, drops the edges that have been marked for
  // deletion, and rebuilds the index over the current tree
  if (iGraphIteration==0){
    EdgePtrList::iterator it;
    for (it=pEdgeListInARG->begin();it!=pEdgeListInARG->end();++it){
      EdgePtr curEdge=*it;
      this->addEdgeToCurrentTree(curEdge);
    }
  }else{
    EdgePtrList::iterator it1=pEdgeListInARG->begin();
    while(it1!=pEdgeListInARG->end()){
      if (!(*it1)->bDeleted){
        ++it1;
      }else{
        it1 = pEdgeListInARG->erase(it1);
      }
    }
  }
  buildTreeIndex();
}

void GraphBuilder::printHaplotypes(){
  unsigned int iTotalSites = pMutationPtrVector->size();
  bool bZeroCellCount=false;
  if (iTotalSites){
    int iReducedSites=iTotalSites;
    if (pConfig->bSNPAscertainment){
      // first see if any expected count exceed actual counts
      bool bSufficientObs=false;
      do{
        bSufficientObs=true;
        AlleleFreqBinPtrSet::iterator it=pConfig->pAlleleFreqBinPtrSet->begin();
        while(bSufficientObs && !bZeroCellCount && it!=pConfig->pAlleleFreqBinPtrSet->end()){
          AlleleFreqBinPtr bin = *it;
          int iExpectedCount = static_cast<int>(bin->dFreq * iReducedSites);
          if (!iExpectedCount && bin->dFreq>0.){
            bZeroCellCount = true;
          }
          else if (bin->iObservedCounts<iExpectedCount){
            bSufficientObs = false;
            --iReducedSites;
          }else{
            ++it;
          }
        }
      }while(!bSufficientObs && !bZeroCellCount);
      if (bZeroCellCount){
        macsMessages()<<"Warning: Some observed SNP counts were zero when they should have been positive.\n"<<
          "No ascertainment correction was applied.\n"<<
            "Try expanding frequency bin sizes and/or increasing mutation rate.\n";
        iReducedSites = 0;
      }else{
        int tally=0;
        for (AlleleFreqBinPtrSet::iterator it=pConfig->pAlleleFreqBinPtrSet->begin();
             it!=pConfig->pAlleleFreqBinPtrSet->end();++it){
          AlleleFreqBinPtr bin = *it;
          double dStart = bin->dStart;
          double dEnd = bin->dEnd;
          int iExpectedCount = static_cast<int>(bin->dFreq * iReducedSites);
          
          tally+=iExpectedCount;
          while(iExpectedCount>0){
            int iRandIndex = static_cast<int>(pRandNumGenerator->unifRV()*iTotalSites);
            MutationPtr mutation = pMutationPtrVector->at(iRandIndex);
            if (!mutation->bPrintOutput && mutation->dFreq>=dStart && mutation->dFreq<=dEnd){
              mutation->bPrintOutput = true;
              --iExpectedCount;
            }
          }
        }
        iReducedSites = tally;
        macsMessages()<<"Total sites reduced from "<<iTotalSites<<" to "<<iReducedSites<<endl;
      }
    }
    // if (iReducedSites){
      // MutationPtrVector::iterator it;
      // copy to a temporary vector if ascertained
    // }
  }
}


void GraphBuilder::printDataStructures(){
  macsMessages()<<endl<<"*** Begin printing structures ***"<<endl;
  
  macsMessages()<<"Full ARG (list of edges)\n";
  for (EdgePtrList::iterator it=pEdgeListInARG->begin();it!=pEdgeListInARG->end();it++){
    EdgePtr curEdge = *it;
    macsMessages()<<"low:ht:"<<curEdge->getBottomNodeRef()->getHeight()<<
      ",type:"<<curEdge->getBottomNodeRef()->getTypeStr()<<
        ",pop:"<<curEdge->getBottomNodeRef()->getPopulation()<<
          ";high:ht:"<<curEdge->getTopNodeRef()->getHeight()<<
            ",type:"<<curEdge->getTopNodeRef()->getTypeStr()<<
              ",pop:"<<curEdge->getTopNodeRef()->getPopulation()<<
                ",del:"<<curEdge->bDeleted<<
                  ";hist:"<<curEdge->iGraphIteration<<endl;
  }
  
  
  macsMessages()<<"Last tree (list of edges)\n";
  EdgePtrVector::iterator it=pEdgeVectorInTree->begin();
  unsigned int count=0;
  while(count<iTotalTreeEdges){
    //    for (EdgePtrVector::iterator it=pEdgeVectorInTree->begin();it!=pEdgeVectorInTree->end();++it){
    EdgePtr curEdge = *it;
    macsMessages()<<"low_ht:"<<curEdge->getBottomNodeRef()->getHeight()<<
      ",type:"<<curEdge->getBottomNodeRef()->getTypeStr()<<
        ",pop:"<<curEdge->getBottomNodeRef()->getPopulation()<<
          ";high_ht:"<<curEdge->getTopNodeRef()->getHeight()<<
            ",type:"<<curEdge->getTopNodeRef()->getTypeStr()<<
              ",pop:"<<curEdge->getTopNodeRef()->getPopulation()<<endl;
    ++count;
    ++it;
  }
  macsMessages()<<"MRCA: "<<localMRCA->getHeight()<<endl;
  macsMessages()<<"Graph grandMRCA: "<<grandMRCA->getHeight()<<endl;
  //    macsMessages()<<"true length:"<<trueLen<<endl;
  
  macsMessages()<<"*** Done printing structures ***"<<endl;
}

string GraphBuilder::getNewickTree(double lastCoalHeight,NodePtr & curNode){
  ostringstream oss;
  if (curNode->getType()==Node::SAMPLE){
    // print the Newick format with the Sample ID followed by length
    SampleNode * pSampleNode = static_cast<SampleNode *>(curNode.get());
    oss<<pSampleNode->iId<<":"<<lastCoalHeight-curNode->getHeight();
  }else if (curNode->getType()==Node::COAL){
    // if the two lower branches are in the current tree, then print the
    // Newick format, and recursively repeat
    if (iGraphIteration==curNode->getBottomEdgeByIndex(0)->iGraphIteration &&
        iGraphIteration==curNode->getBottomEdgeByIndex(1)->iGraphIteration){
      oss<<"("<<getNewickTree(curNode->getHeight(),
                             curNode->getBottomEdgeByIndex(0)->getBottomNodeRef())
      <<","<<getNewickTree(curNode->getHeight(),
                             curNode->getBottomEdgeByIndex(1)->getBottomNodeRef())
      <<")";
                             // if we are at the MRCA we don't need to output the branch length since
                             // it is obviously 0 length
                             if (curNode!=localMRCA) oss<<":"<<lastCoalHeight-curNode->getHeight();
                             //            cout<<"got here\n";
    }else{
      for(int i=0;i<2;++i){
        if (curNode->getBottomEdgeByIndex(i)->iGraphIteration==iGraphIteration){
          oss<<getNewickTree(lastCoalHeight,
                             curNode->getBottomEdgeByIndex(i)->getBottomNodeRef());
        }
      }
    }
  }else {
    // this is for everything else(e.g. migration, xover nodes),
    // don't print anything, but recursively
    // descend down the graph
    oss<<getNewickTree(lastCoalHeight,
                       curNode->getBottomEdgeByIndex(0)->getBottomNodeRef());
  }
  return oss.str();
}
