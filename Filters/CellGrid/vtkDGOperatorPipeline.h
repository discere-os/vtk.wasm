#ifndef vtkDGOperatorPipeline_h
#define vtkDGOperatorPipeline_h

#include "vtkDGArrayParameterIterator.h"
#include "vtkDGAssembleCell.h"
#include "vtkDGCell.h"
#include "vtkDGOperatorScratch.h"

VTK_ABI_NAMEPSPACE_BEGIN

class vtkDGOperatorPipeline
{
public:
  struct PipelineBase
  {
    vtkDGOperatorScratch AttributeScratch;
  };

  struct PipelineWithShapeNormalization : PipelineBase
  {
    vtkDGOperatorScratch ShapeScratch;
  }

  vtkDGOperatorPipeline(
    vtkDGCell* cellType, vtkCellAttribute* cellAtt,
    vtkStringToken operationName)
  {
    auto cellTypeInfo = cellAtt->GetCellTypeInfo(cellType->GetClassName());
    if (cellTypeInfo.FunctionSpace == "Side"_token)
    {
      this->Pipeline = std::make_unique<Pipeline<Side>>(
    // Populate this->Pipeline with a templated subclass of PipelineBase
    // based on information in cellType and cellAtt->GetCellTypeInfo.
  }

  template<typename InputIteratorType, typename OutputIteratorType>
  bool Apply(InputIteratorType* inputIter, OutputIteratorType* outputIter);

protected:
  std::unique_ptr<PipelineBase> Pipeline;
};

VTK_ABI_NAMESPACE_END

#endif // vtkDGOperatorPipeline_h
