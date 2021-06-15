For this project, we'll create a simple program using OOPS that solves the wave equation on a domain with outflow boundaries. Being by building a new project directory for the program:

    cd <path to OOPS base directory>
    mkdir WaveEquation
    cd WaveEquation
    mkdir include
    mkdir src

The `include` folder will contain any header files specific to the `WaveEquation` project, and `src` will hold the `main` file and any additional source files required.

Before we start writing our code, remember that the wave equation in one dimension takes the form

![d_tt \phi - d_xx \phi = 0](https://bit.ly/3gtMwtE).

OOPS can't solve this in its current form because the time integrator expects it to be first order in space. Therefore, we make the definition ![\pi = d_t \phi](https://bit.ly/3wrP5TI), which suggests the ODE system

![d_t \phi = \pi](https://bit.ly/3cJIBbb),

![d_t \pi = d_xx \phi](https://bit.ly/3d0bVKL).

OOPS can actually solve this as is because we can just define a second-order derivative operator, but it's also easy to reduce it one more time to a set of three first-order equations with the definition ![\chi = d_x \phi](https://bit.ly/3cHdYTG), yielding the three equations

![d_t \phi = \pi](https://bit.ly/3cJIBbb),

![d_t \pi = d_x \chi](https://bit.ly/3cHe6m8),

![d_t \chi = d_x \pi](https://bit.ly/3vjWmnr),

where the third equation is derived by recognizing that partial derivatives must commute. Despite the two systems being mathematically identical and producing valid solutions to the wave equation, they exhibit very different numerical properties, with the first-order system being more dispersive and the second-order system being more diffusive. (Additionally, notice that in the first-order formulation, neither ![\pi](https://bit.ly/2SsTPtM) nor ![\chi](https://bit.ly/3zAXnLh) depend on ![\phi](https://bit.ly/3iBR5F0) any longer, reducing the solution to the latter to a simple integration problem.)

To solve these equations, we also need to define adequate boundary conditions. For an outflow condition, we want the wave to move off the grid smoothly without affecting the interior solution at all. This corresponds to the condition

![d_t \phi = \pm \phi](https://bit.ly/2Sxlnhm)

at the left (+) and right (-) boundaries, with similar conditions for ![\pi](https://bit.ly/2SsTPtM) and ![\chi](https://bit.ly/3zAXnLh). The astute reader may say, "Wait a second! We just had a second-order system that only needed two boundaries, and now we have six! Where are the extra boundaries coming from? Isn't the system overdetermined?" Technically speaking, this is true. We only have two _unique_ boundary conditions; the remaining four, to be valid boundaries, must satisfy a set of constraint equations. In the case of the scalar wave equation, these constraints are just the additional definitions we used to reduce the order of the original PDE. Remember that ![\phi](https://bit.ly/3iBR5F0) is the solution to the wave equation -- we can impose boundaries on the wave equation, then use ![\pi = d_t \phi](https://bit.ly/3wrP5TI) and ![\chi = d_x \phi](https://bit.ly/3cHdYTG) to derive their boundaries (which happen to be exactly the same in our case). For other systems, such as BSSN formulation of the Einstein equations, these constraints are considerably more complicated.

For the system to be well-defined, the one last piece comes in the form of initial conditions. Like when we defined our boundaries, our system is overdetermined: we only have two initial conditions in the original wave equation, but now we have three first-order equations in time. Therefore, two of our boundaries cannot be independent. The usual initial conditions for the wave equation are for ![\phi](https://bit.ly/3iBR5F0) and ![d_t\phi](https://bit.ly/3wpxIDf), so we are free to choose initial conditions for ![\phi](https://bit.ly/3iBR5F0) and ![\pi = d_t \phi](https://bit.ly/3wrP5TI). However, the condition for ![\chi](https://bit.ly/3zAXnLh) must satisfy the constraint ![\chi = d_x \phi](https://bit.ly/3cHdYTG), so if we define

![\phi(x,0) = f(x)](https://bit.ly/3pUisvA),

![\pi(x,0) = g(x)](https://bit.ly/35sv8QJ),

We must also define

![\chi(x,0) = d_x f(x)](https://bit.ly/3gph8xK).